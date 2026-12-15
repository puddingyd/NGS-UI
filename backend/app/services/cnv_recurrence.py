"""In-house CNV frequency (院內頻率) for NCKUH WES gCNV calls.

Same idea as the SNV WES recurrence table (``acmg_engine/recurrence.py``), with
the rules the user chose after the 2026-12-14 surveys
(``scripts/cnv_recurrence/survey.py``):

* Only NCKUH WES cases (gCNV), sample ID YYW／YYWE, not a ``…T`` test sample.
* Only cases whose secondary analysis ran after the alt-aware BWA fix
  (:data:`SINCE`) and whose gCNV VCF and tertiary CNV table were both rebuilt
  from that BAM.
* Two separate tables by capture reagent (:func:`reagent_group`): a case is only
  compared with patients of its own group, and a group is used only once it has
  :data:`MIN_PATIENTS` patients (the case's own patient not counted).
* Same event = same chromosome and direction (DEL/DUP); the other patient's
  overlapping segments are joined; then the shared bases inside capture targets
  must be ≥70% of both sides, or ≥99% of the event's captured bases lie inside
  the other patient's segments (AnnotSV does the same for benign regions).
  Without captured bases the genomic bp are used instead.
* Common = ≥2% of the group's patients and ≥3 patients.
* A common event stays visible in a case when another case marked the same
  event as Causative (status 1); :func:`sync_marked` keeps that list from the
  saved reports (user, 2026-12-15).

The table is updated after tertiary publication and pruned when pipeline
output is deleted; ``scripts/update_cnv_recurrence.py --all`` backfills.
Loading a case only reads the table (:func:`annotate`).
"""
from __future__ import annotations

import bisect
import csv
import fcntl
import gzip
import json
import os
import re
import sqlite3
import threading
from collections import defaultdict
from datetime import datetime, timedelta, timezone
from pathlib import Path

from . import storage
from .acmg_engine import recurrence as snv_recurrence

TAIPEI = timezone(timedelta(hours=8))
CONTRIB_VERSION = 1

# Capture reagent: 26WE0147 onwards and 26W… samples use the new reagent (user, 2026-12-14).
REAGENT_NEW_YEAR = 26
REAGENT_NEW_26WE_FROM = 147
REAGENT_GROUPS = ("old", "new")
REAGENT_LABEL = {"old": "舊試劑", "new": "新試劑"}
_REAGENT_ID = re.compile(r"^(\d{2})(WE?)(\d+)")

# alt-aware BWA fix deployed (pipeline backups *.bak-202611301400)
SINCE_TEXT = os.environ.get("NGS_UI_CNV_RECURRENCE_SINCE", "").strip() or "2026-11-30T14:00"
RECIPROCAL = 0.7
CONTAIN = 0.99
COMMON_FRACTION = 0.02
COMMON_MIN_CARRIERS = 3
MIN_PATIENTS = 100

REFERENCE_DIRS = ("/datalake_Intermediate/pipeline/reference/hg38",
                  "/home/datalake_Intermediate/pipeline/reference/hg38",
                  "/home/pipeline/reference/hg38")


# ── small helpers ────────────────────────────────────────────────────────
def reagent_group(sample_id: str) -> str:
    """``old``／``new`` capture reagent from the sample ID ("" for non-WES IDs)."""
    match = _REAGENT_ID.match(snv_recurrence.base_sample_id(sample_id))
    if not match:
        return ""
    year, kind, number = int(match.group(1)), match.group(2), int(match.group(3))
    if year != REAGENT_NEW_YEAR:
        return "new" if year > REAGENT_NEW_YEAR else "old"
    if kind == "W":
        return "new"
    return "new" if number >= REAGENT_NEW_26WE_FROM else "old"


def parse_since(text: str) -> float:
    value = datetime.fromisoformat(text)
    if value.tzinfo is None:
        value = value.replace(tzinfo=TAIPEI)
    return value.timestamp()


SINCE = parse_since(SINCE_TEXT)


def norm_chrom(value) -> str:
    text = str(value or "").strip()
    if not text:
        return ""
    return text if text.lower().startswith("chr") else "chr" + text


def _int(value) -> int | None:
    try:
        return int(float(str(value).strip()))
    except (TypeError, ValueError):
        return None


def _load_json(path: Path) -> dict:
    try:
        data = json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    return data if isinstance(data, dict) else {}


def _scoped(directory: Path, sample_id: str, name: str) -> Path:
    prefixed = directory / f"{sample_id}.{name}"
    return prefixed if prefixed.exists() else directory / name


def _stat(path: Path | None):
    if not path:
        return None
    try:
        return path.stat()
    except OSError:
        return None


# ── capture targets ──────────────────────────────────────────────────────
class Targets:
    """Merged capture intervals per chromosome (0-based half-open)."""

    def __init__(self, intervals: dict[str, list[tuple[int, int]]], source: str = ""):
        self.source = source
        self.starts: dict[str, list[int]] = {}
        self.ends: dict[str, list[int]] = {}
        self.cum: dict[str, list[int]] = {}
        for chrom, items in intervals.items():
            merged: list[list[int]] = []
            for start, end in sorted(items):
                if merged and start <= merged[-1][1]:
                    merged[-1][1] = max(merged[-1][1], end)
                else:
                    merged.append([start, end])
            self.starts[chrom] = [s for s, _ in merged]
            self.ends[chrom] = [e for _, e in merged]
            cum = [0]
            for s, e in merged:
                cum.append(cum[-1] + e - s)
            self.cum[chrom] = cum

    def captured_bp(self, chrom: str, start: int, end: int) -> int:
        """Bases of [start, end) inside capture targets."""
        starts = self.starts.get(chrom)
        if not starts or end <= start:
            return 0
        first = bisect.bisect_right(self.ends[chrom], start)
        last = bisect.bisect_left(starts, end) - 1
        if last < first:
            return 0
        cum = self.cum[chrom]
        total = cum[last + 1] - cum[first]
        total -= max(0, start - starts[first])
        total -= max(0, self.ends[chrom][last] - end)
        return max(total, 0)


def load_targets(path: Path) -> Targets:
    """BED (0-based) or Picard interval_list (1-based, ``@`` header)."""
    path = Path(path)
    opener = gzip.open if path.suffix == ".gz" else open
    intervals: dict[str, list[tuple[int, int]]] = defaultdict(list)
    interval_list = path.name.endswith((".interval_list", ".interval_list.gz"))
    with opener(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line.strip() or line.startswith(("@", "#", "track", "browser")):
                if line.startswith("@"):
                    interval_list = True
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            start, end = _int(parts[1]), _int(parts[2])
            if start is None or end is None:
                continue
            if interval_list:
                start -= 1
            if end > start:
                intervals[norm_chrom(parts[0])].append((start, end))
    return Targets(intervals, str(path))


def targets_path() -> Path | None:
    """Capture intervals: setting → gCNV PON interval list → Illumina Exome BED."""
    from .. import config
    configured = str(getattr(config, "CNV_RECURRENCE_TARGETS", "") or "").strip()
    candidates = [Path(configured)] if configured else []
    for ref in REFERENCE_DIRS:
        candidates.append(Path(ref) / "gcnv_pon" / "filtered.interval_list")
    for ref in REFERENCE_DIRS:
        candidates.append(Path(ref) / "Illumina_Exome_TargetedRegions_v1.2.hg38.bed")
    return next((c for c in candidates if c.is_file()), None)


_TARGETS_LOCK = threading.Lock()
_TARGETS: tuple[tuple, Targets | None] | None = None


def shared_targets() -> Targets | None:
    """Process-wide capture intervals, reloaded when the file changes."""
    global _TARGETS
    path = targets_path()
    st = _stat(path)
    key = (str(path), st.st_size, st.st_mtime_ns) if st else ("",)
    with _TARGETS_LOCK:
        if _TARGETS is None or _TARGETS[0] != key:
            targets = None
            if path and st:
                try:
                    targets = load_targets(path)
                except OSError:
                    targets = None
            _TARGETS = (key, targets)
        return _TARGETS[1]


# ── CNV segments ─────────────────────────────────────────────────────────
def read_segments(path: Path) -> list[tuple[str, str, int, int]]:
    """Called DEL/DUP full rows of an AnnotSV CNV table: (chrom, type, start0, end)."""
    out = []
    with open(path, encoding="utf-8", errors="replace", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader, None) or []
        col = {name: i for i, name in enumerate(header)}
        sample_idx = col["FORMAT"] + 1 if "FORMAT" in col else -1

        def get(row, name):
            i = col.get(name)
            return row[i] if i is not None and i < len(row) else ""

        for row in reader:
            if not row or get(row, "Annotation_mode").strip().lower() != "full":
                continue
            sv_type = get(row, "SV_type").strip().upper()
            if sv_type not in ("DEL", "DUP"):
                continue
            fmt = get(row, "FORMAT").strip()
            sample = row[sample_idx] if 0 <= sample_idx < len(row) else ""
            values = dict(zip(fmt.split(":"), sample.split(":"))) if fmt and sample else {}
            if values.get("GT", "").replace("|", "/") in ("0", "0/0", "./.", "."):
                continue
            start, end = _int(get(row, "SV_start")), _int(get(row, "SV_end"))
            chrom = norm_chrom(get(row, "SV_chrom"))
            if start is None or end is None or not chrom or end < start:
                continue
            out.append((chrom, sv_type, start - 1, end))
    return out


def _find_cnv_tsv(sample_dir: Path, source_id: str, sample_id: str) -> Path | None:
    folder = Path(sample_dir) / "06_cnv_sv"
    for sid in (source_id, sample_id):
        exact = folder / f"{sid}.cnv.annotated.tsv"
        if exact.is_file():
            return exact
    matches = sorted(folder.glob("*.cnv.annotated.tsv")) if folder.is_dir() else []
    return matches[0] if len(matches) == 1 else None


def _pipeline_type(source: dict, sample_id: str) -> str:
    pipeline = str(source.get("pipeline_type") or "").lower()
    if pipeline:
        return pipeline
    lowered = sample_id.lower()
    if lowered.endswith("-dragen"):
        return "dragen"
    if lowered.endswith(("-nckuh", "-inhouse")):
        return "nckuh"
    return ""


def _scope(post: Path, sample_id: str) -> tuple[dict, str | None]:
    """(pipeline_source, reason the case is outside the scope or None)."""
    from .test_types import normalize_test_type

    if not snv_recurrence.is_wes_sample_id(sample_id):
        return {}, "檢體編號不在納入範圍（只收 YYW／YYWE）"
    if snv_recurrence.is_test_sample(sample_id):
        return {}, "測試檢體（T）"
    if not reagent_group(sample_id):
        return {}, "無法判斷試劑"
    if not post.is_dir():
        return {}, "不是個案目錄"
    source = _load_json(_scoped(post, sample_id, "pipeline_source.json"))
    if _pipeline_type(source, sample_id) == "dragen":
        return source, "DRAGEN（只算 NCKUH gCNV）"
    manifest = _load_json(_scoped(post, sample_id, "snv_indel.review.tsv.source.json"))
    test_type = normalize_test_type(str(manifest.get("test_type") or source.get("seq_type") or ""),
                                    sample_id=sample_id, default="")
    if test_type != "WES":
        return source, f"非 WES（{test_type or '未知'}）"
    return source, None


def case_contribution(sample_dir: Path, sample_id: str, roster: dict | None = None,
                      since: float | None = None) -> dict:
    """One case's contribution or why it is not counted.

    Returns ``{"status": "ok", "reagent", "patient", "analyzed", "signature",
    "cnv_tsv"}`` or ``{"status": "skip", "reason"}``.
    """
    since = SINCE if since is None else since
    sample_dir = Path(sample_dir)
    post = sample_dir / "08_postprocessing"
    detail = {"reagent": reagent_group(sample_id), "batch": "", "bam_mtime": None,
              "gcnv_mtime": None, "tertiary_mtime": None}

    def skip(reason: str) -> dict:
        return {"status": "skip", "reason": reason, "detail": detail}

    source, reason = _scope(post, sample_id)
    if reason:
        return skip(reason)
    source_id = str(source.get("source_sample_id") or "").strip() or snv_recurrence.base_sample_id(sample_id)
    cnv_tsv = _find_cnv_tsv(sample_dir, source_id, sample_id)
    tsv = _stat(cnv_tsv)
    detail["tertiary_mtime"] = tsv.st_mtime if tsv else None
    vcf = str(source.get("source_vcf_path") or "").strip()
    bam = gcnv = None
    if vcf:
        from . import host_paths
        vcf_path = Path(host_paths.localize(vcf))
        input_dir = vcf_path.parents[1] if vcf_path.parent.name == "04_snv_indel" else vcf_path.parent
        detail["batch"] = input_dir.parent.name
        bam = _stat(input_dir / "02_alignment" / f"{source_id}.aligned.sorted.bam")
        gcnv = _stat(input_dir / "05_cnv_sv" / f"{source_id}.gcnv.vcf.gz")
        detail["bam_mtime"] = bam.st_mtime if bam else None
        detail["gcnv_mtime"] = gcnv.st_mtime if gcnv else None
    if not cnv_tsv:
        return skip("沒有 06 cnv.annotated.tsv（未跑 gCNV）")
    if not vcf:
        return skip("pipeline_source 沒有二級 VCF 路徑，無法判斷分析日期")
    if bam is None and gcnv is None:
        return skip("找不到二級 BAM 與 gCNV VCF，無法判斷分析日期")
    analyzed = (bam or gcnv).st_mtime
    if analyzed < since:
        return skip("二級分析早於 alt-aware 修正")
    # The gCNV calls and the tertiary annotation must both come from this BAM.
    if gcnv is None:
        return skip("找不到二級 gCNV VCF")
    if bam is not None and gcnv.st_mtime < bam.st_mtime:
        return skip("gCNV 早於 BAM（gCNV 還沒用新的 BAM 重跑）")
    if tsv is None or tsv.st_mtime < gcnv.st_mtime:
        return skip("三級 CNV 註解早於二級 gCNV（三級還沒重跑）")
    meta = _load_json(_scoped(post, sample_id, "sample_metadata.json"))
    mrn = str(meta.get("mrn") or "").strip() or snv_recurrence._roster_mrn(roster, sample_id, source_id)
    reagent = detail["reagent"]
    return {
        "status": "ok",
        "reason": "",
        "detail": detail,
        "reagent": reagent,
        "patient": snv_recurrence.patient_key(sample_id, mrn),
        "analyzed": analyzed,
        "cnv_tsv": cnv_tsv,
        "signature": {
            "version": CONTRIB_VERSION, "reagent": reagent, "mrn": mrn,
            "tsv_size": tsv.st_size, "tsv_mtime_ns": tsv.st_mtime_ns,
            "bam_mtime_ns": bam.st_mtime_ns if bam else None,
            "gcnv_mtime_ns": gcnv.st_mtime_ns,
        },
    }


# ── SQLite store ─────────────────────────────────────────────────────────
class CnvRecurrence:
    """One row per counted case and its called segments."""

    def __init__(self, path: Path, *, readonly: bool = False):
        self.path = Path(path)
        if readonly:
            self.conn = sqlite3.connect(f"file:{self.path}?mode=ro", uri=True, timeout=30,
                                        check_same_thread=False)
            return
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.conn = sqlite3.connect(self.path, timeout=30, check_same_thread=False)
        storage.apply_sqlite_journal_mode(self.conn, self.path)
        self.conn.executescript(
            """
            CREATE TABLE IF NOT EXISTS samples (
                sample_id TEXT PRIMARY KEY, reagent TEXT NOT NULL, patient_key TEXT NOT NULL,
                analyzed REAL NOT NULL, signature TEXT NOT NULL, segment_count INTEGER NOT NULL,
                updated_at TEXT NOT NULL);
            CREATE TABLE IF NOT EXISTS segments (
                sample_id TEXT NOT NULL, chrom TEXT NOT NULL, sv_type TEXT NOT NULL,
                start INTEGER NOT NULL, end INTEGER NOT NULL);
            CREATE INDEX IF NOT EXISTS segments_sample ON segments(sample_id);
            CREATE TABLE IF NOT EXISTS marked (
                sample_id TEXT PRIMARY KEY, signature TEXT NOT NULL, updated_at TEXT NOT NULL);
            CREATE TABLE IF NOT EXISTS marked_events (
                sample_id TEXT NOT NULL, event_id TEXT NOT NULL, chrom TEXT NOT NULL,
                sv_type TEXT NOT NULL, start INTEGER NOT NULL, end INTEGER NOT NULL);
            CREATE INDEX IF NOT EXISTS marked_events_sample ON marked_events(sample_id);
            """
        )

    def close(self) -> None:
        self.conn.close()

    def upsert_sample(self, sample_id: str, reagent: str, patient: str, analyzed: float,
                      signature: dict, segments) -> int:
        rows = [(sample_id, c, t, s, e) for c, t, s, e in segments]
        now = datetime.now(TAIPEI).strftime("%Y-%m-%dT%H:%M:%S%z")
        with self.conn:
            self.conn.execute("DELETE FROM segments WHERE sample_id=?", (sample_id,))
            self.conn.executemany("INSERT INTO segments VALUES (?,?,?,?,?)", rows)
            self.conn.execute(
                "INSERT OR REPLACE INTO samples VALUES (?,?,?,?,?,?,?)",
                (sample_id, reagent, patient, float(analyzed),
                 json.dumps(signature, sort_keys=True), len(rows), now))
        return len(rows)

    def remove_sample(self, sample_id: str) -> bool:
        with self.conn:
            self.conn.execute("DELETE FROM segments WHERE sample_id=?", (sample_id,))
            cur = self.conn.execute("DELETE FROM samples WHERE sample_id=?", (sample_id,))
        return cur.rowcount > 0

    def stored_signature(self, sample_id: str) -> dict | None:
        row = self.conn.execute("SELECT signature FROM samples WHERE sample_id=?", (sample_id,)).fetchone()
        return json.loads(row[0]) if row else None

    def sample_ids(self) -> set[str]:
        return {r[0] for r in self.conn.execute("SELECT sample_id FROM samples")}

    def patient_of(self, sample_id: str) -> str | None:
        row = self.conn.execute("SELECT patient_key FROM samples WHERE sample_id=?", (sample_id,)).fetchone()
        return row[0] if row else None

    def listing(self) -> list[tuple[str, str, str, int, str]]:
        return list(self.conn.execute(
            "SELECT sample_id, reagent, patient_key, segment_count, updated_at FROM samples "
            "ORDER BY reagent, sample_id"))

    def group_patients(self) -> dict[str, int]:
        out = {g: 0 for g in REAGENT_GROUPS}
        for reagent, n in self.conn.execute(
                "SELECT reagent, COUNT(DISTINCT patient_key) FROM samples GROUP BY reagent"):
            out[reagent] = n
        return out

    def marked_signature(self, sample_id: str) -> str | None:
        row = self.conn.execute("SELECT signature FROM marked WHERE sample_id=?", (sample_id,)).fetchone()
        return row[0] if row else None

    def set_marked(self, sample_id: str, signature: str, events) -> None:
        now = datetime.now(TAIPEI).strftime("%Y-%m-%dT%H:%M:%S%z")
        with self.conn:
            self.conn.execute("DELETE FROM marked_events WHERE sample_id=?", (sample_id,))
            self.conn.executemany("INSERT INTO marked_events VALUES (?,?,?,?,?,?)",
                                  [(sample_id, *event) for event in events])
            self.conn.execute("INSERT OR REPLACE INTO marked VALUES (?,?,?)", (sample_id, signature, now))

    def remove_marked(self, sample_id: str) -> bool:
        with self.conn:
            self.conn.execute("DELETE FROM marked_events WHERE sample_id=?", (sample_id,))
            cur = self.conn.execute("DELETE FROM marked WHERE sample_id=?", (sample_id,))
        return cur.rowcount > 0

    def marked_rows(self):
        try:
            return list(self.conn.execute(
                "SELECT sample_id, chrom, sv_type, start, end FROM marked_events"))
        except sqlite3.OperationalError:  # table from before marked events existed (read-only open)
            return []

    def cohort_rows(self):
        """Segments of one sample per patient and group (latest secondary analysis)."""
        chosen: dict[tuple[str, str], tuple[float, str]] = {}
        for sid, reagent, patient, analyzed in self.conn.execute(
                "SELECT sample_id, reagent, patient_key, analyzed FROM samples"):
            key = (reagent, patient)
            if key not in chosen or (analyzed, sid) > chosen[key]:
                chosen[key] = (analyzed, sid)
        keep = {sid: key for key, (_, sid) in chosen.items()}
        for sid, chrom, sv_type, start, end in self.conn.execute(
                "SELECT sample_id, chrom, sv_type, start, end FROM segments"):
            key = keep.get(sid)
            if key:
                yield key[0], key[1], chrom, sv_type, start, end


# ── updating (CLI and tertiary hook) ─────────────────────────────────────
def sync_cases(store: CnvRecurrence, root: Path, sample_ids=None, *, force: bool = False,
               prune: bool = False, dry_run: bool = False, roster: dict | None = None,
               since: float | None = None, progress=None) -> dict:
    """Add/replace the given cases (every directory under ``root`` when None)."""
    root = Path(root)
    if roster is None:
        roster = snv_recurrence.load_roster()
    if sample_ids is None:
        sample_ids = sorted(p.name for p in root.iterdir()
                            if p.is_dir() and not p.name.startswith((".", "_")))
    summary = {"added": [], "updated": [], "unchanged": [], "skipped": {}, "removed": [], "cases": {}}
    seen = set()
    seen_info: dict[str, tuple[str, str]] = {}
    for index, sid in enumerate(sample_ids, 1):
        if progress:
            progress(index, len(sample_ids), sid)
        info = case_contribution(root / sid, sid, roster, since)
        summary["cases"][sid] = dict(info.get("detail") or {}, status=info["status"],
                                     reason=info.get("reason") or "", patient=info.get("patient", ""))
        if info["status"] != "ok":
            summary["skipped"][sid] = info["reason"]
            if store.stored_signature(sid) is not None:
                if not dry_run:
                    store.remove_sample(sid)
                summary["removed"].append(sid)
            continue
        seen.add(sid)
        seen_info[sid] = (info["reagent"], info["patient"])
        old = store.stored_signature(sid)
        if old == info["signature"] and not force:
            summary["unchanged"].append(sid)
            continue
        if not dry_run:
            store.upsert_sample(sid, info["reagent"], info["patient"], info["analyzed"],
                                info["signature"], read_segments(info["cnv_tsv"]))
        summary["updated" if old else "added"].append(sid)
    if prune:
        for sid in sorted(store.sample_ids() - seen):
            if not dry_run:
                store.remove_sample(sid)
            summary["removed"].append(sid)
    if dry_run:
        summary["patients"] = _projected_patients(store, summary, seen_info)
    else:
        summary["patients"] = store.group_patients()
    return summary


def _projected_patients(store: CnvRecurrence, summary: dict, seen_info: dict) -> dict[str, int]:
    """Patients per group the table would have after this (dry) run."""
    removed = set(summary["removed"])
    rows = {sid: (reagent, patient) for sid, reagent, patient in store.conn.execute(
        "SELECT sample_id, reagent, patient_key FROM samples") if sid not in removed}
    rows.update(seen_info)
    out = {g: set() for g in REAGENT_GROUPS}
    for reagent, patient in rows.values():
        out.setdefault(reagent, set()).add(patient)
    return {g: len(v) for g, v in out.items()}


def update_locked(sample_ids=None, *, remove=(), db: Path | None = None, root: Path | None = None,
                  prune: bool = False, force: bool = False, dry_run: bool = False,
                  roster: dict | None = None, since: float | None = None, progress=None) -> dict:
    """Add/refresh/remove cases under the table's file lock."""
    from .. import config
    db = Path(db or config.CNV_RECURRENCE_DB)
    root = Path(root or config.PIPELINE_OUT_ROOT)
    db.parent.mkdir(parents=True, exist_ok=True)
    with open(str(db) + ".lock", "w") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        store = CnvRecurrence(db)
        try:
            removed = [sid for sid in remove if dry_run or store.remove_sample(sid)]
            summary = {"added": [], "updated": [], "unchanged": [], "skipped": {}, "removed": removed,
                       "patients": store.group_patients()}
            if sample_ids is None or sample_ids:
                summary = sync_cases(store, root, sample_ids, force=force, prune=prune, dry_run=dry_run,
                                     roster=roster, since=since, progress=progress)
                summary["removed"] = removed + summary["removed"]
        finally:
            store.close()
    return summary


# ── events marked Causative (status 1) in saved reports ──────────────────
_MERGED_CNV = re.compile(r"^MERGED-CNV-(.+)-(\d+)-(\d+)-(DEL|DUP)$")
_SNV_ID = re.compile(r"^(chr)?[0-9A-Za-z]+-\d+-[^-]+-[^-]+$")


def causative_ids(statuses) -> list[str]:
    """Report keys whose status includes 1 (Causative)."""
    out = []
    for key, value in (statuses or {}).items():
        if "1" in [part.strip() for part in str(value or "").split(",")]:
            out.append(str(key))
    return sorted(out)


def read_events(path: Path) -> dict[str, tuple[str, str, int, int]]:
    """DEL/DUP full rows of an AnnotSV CNV table by AnnotSV_ID: (chrom, type, start0, end)."""
    out = {}
    with open(path, encoding="utf-8", errors="replace", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader, None) or []
        col = {name: i for i, name in enumerate(header)}

        def get(row, name):
            i = col.get(name)
            return row[i] if i is not None and i < len(row) else ""

        for row in reader:
            if not row or get(row, "Annotation_mode").strip().lower() != "full":
                continue
            sv_type = get(row, "SV_type").strip().upper()
            start, end = _int(get(row, "SV_start")), _int(get(row, "SV_end"))
            chrom = norm_chrom(get(row, "SV_chrom"))
            event_id = get(row, "AnnotSV_ID").strip()
            if sv_type in ("DEL", "DUP") and event_id and chrom and start is not None and end is not None:
                out[event_id] = (chrom, sv_type, start - 1, end)
    return out


def _marked_plan(sample_id: str, keys: list[str], cnv_tsv: Path | None):
    """(signature, events) for the Causative keys of one case."""
    events, others = [], []
    for key in keys:
        match = _MERGED_CNV.match(key)
        if match:
            chrom, start, end, sv_type = match.groups()
            events.append((key, norm_chrom(chrom), sv_type, int(start) - 1, int(end)))
        else:
            others.append(key)
    tsv_stat = None
    if others and cnv_tsv is not None:
        st = _stat(cnv_tsv)
        if st:
            tsv_stat = [str(cnv_tsv), st.st_size, st.st_mtime_ns]
    signature = json.dumps({"keys": keys, "tsv": tsv_stat}, sort_keys=True)

    def load():
        found = list(events)
        if tsv_stat:
            table = read_events(cnv_tsv)
            found += [(key, *table[key]) for key in others if key in table]
        return found
    return signature, load


def sync_marked(sample_id: str, statuses, *, db: Path | None = None,
                cnv_tsv: Path | None = None) -> bool:
    """Record the case's CNV events marked Causative; returns whether the table changed."""
    from .. import config
    db = Path(db or config.CNV_RECURRENCE_DB)
    keys = [key for key in causative_ids(statuses) if not _SNV_ID.match(key)]
    if not keys and not db.is_file():
        return False
    if cnv_tsv is None and keys:
        from . import sample_layout
        try:
            cnv_tsv = sample_layout.cnv_tsv(sample_id)
        except Exception:
            cnv_tsv = None
    signature, load = _marked_plan(sample_id, keys, cnv_tsv)
    db.parent.mkdir(parents=True, exist_ok=True)
    with open(str(db) + ".lock", "w") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        store = CnvRecurrence(db)
        try:
            if not keys:
                return store.remove_marked(sample_id)
            if store.marked_signature(sample_id) == signature:
                return False
            store.set_marked(sample_id, signature, load())
            return True
        finally:
            store.close()


def forget_marked(sample_id: str, *, db: Path | None = None) -> bool:
    return sync_marked(sample_id, {}, db=db)


def backfill_marked(*, db: Path | None = None) -> int:
    """Sync every registered case's Causative CNV events (startup; only changed cases are read)."""
    from . import sample_layout
    changed = 0
    for sample_id in sample_layout.iter_sample_ids():
        try:
            meta = json.loads(sample_layout.state_file(sample_id, "sample_metadata.json")
                              .read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
        if isinstance(meta, dict) and sync_marked(sample_id, meta.get("status") or {}, db=db):
            changed += 1
    return changed


# ── matching ─────────────────────────────────────────────────────────────
def _union(spans: list[tuple[int, int]]) -> list[tuple[int, int]]:
    merged: list[list[int]] = []
    for start, end in sorted(spans):
        if merged and start <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    return [(s, e) for s, e in merged]


def same_event(targets: Targets | None, chrom: str, query: tuple[int, int],
               spans: list[tuple[int, int]]) -> bool:
    """Whether one patient's overlapping segments count as the same event."""
    union = _union(spans)
    q_start, q_end = query

    def size(start, end):
        return targets.captured_bp(chrom, start, end) if use_cap else max(0, end - start)

    use_cap = targets is not None
    if use_cap:
        q_size = size(q_start, q_end)
        o_size = sum(size(s, e) for s, e in union)
        if q_size <= 0 or o_size <= 0:
            use_cap = False
    if not use_cap:
        q_size = size(q_start, q_end)
        o_size = sum(size(s, e) for s, e in union)
    if q_size <= 0 or o_size <= 0:
        return False
    shared = 0
    for start, end in union:
        lo, hi = max(start, q_start), min(end, q_end)
        if hi > lo:
            shared += size(lo, hi)
    if shared / q_size >= CONTAIN - 1e-9:
        return True
    return min(shared / q_size, shared / o_size) >= RECIPROCAL - 1e-9


class Cohort:
    """Per reagent group: patients and their segments by (chrom, type)."""

    def __init__(self, rows, targets: Targets | None):
        self.targets = targets
        self.sample_patient: dict[str, str] = {}
        self.patients: dict[str, set[str]] = {g: set() for g in REAGENT_GROUPS}
        index: dict[tuple, list[tuple[int, int, str]]] = defaultdict(list)
        for reagent, patient, chrom, sv_type, start, end in rows:
            self.patients.setdefault(reagent, set()).add(patient)
            index[(reagent, chrom, sv_type)].append((int(start), int(end), patient))
        self.index = {}
        for key, items in index.items():
            items.sort()
            self.index[key] = (items, [x[0] for x in items], max(x[1] - x[0] for x in items))

    def set_marked(self, rows) -> None:
        self.marked: dict[tuple[str, str], list[tuple[int, int, str]]] = defaultdict(list)
        for sample_id, chrom, sv_type, start, end in rows:
            self.marked[(chrom, sv_type)].append((int(start), int(end), sample_id))

    def marked_by(self, chrom: str, sv_type: str, start: int, end: int, exclude_sample: str) -> list[str]:
        """Other cases that marked the same event Causative."""
        out = set()
        for s, e, sample_id in getattr(self, "marked", {}).get((chrom, sv_type), ()):
            if sample_id != exclude_sample and e > start and s < end \
                    and same_event(self.targets, chrom, (start, end), [(s, e)]):
                out.add(sample_id)
        return sorted(out)

    def add_patients(self, reagent: str, patients) -> None:
        self.patients.setdefault(reagent, set()).update(patients)

    def denominator(self, reagent: str, exclude_patient: str | None) -> int:
        group = self.patients.get(reagent) or set()
        return len(group) - (1 if exclude_patient in group else 0)

    def carriers(self, reagent: str, chrom: str, sv_type: str, start: int, end: int,
                 exclude_patient: str | None) -> int:
        entry = self.index.get((reagent, chrom, sv_type))
        if not entry or end <= start:
            return 0
        items, starts, max_len = entry
        lo = bisect.bisect_left(starts, start - max_len)
        hi = bisect.bisect_left(starts, end)
        by_patient: dict[str, list[tuple[int, int]]] = defaultdict(list)
        for s, e, patient in items[lo:hi]:
            if e > start and patient != exclude_patient:
                by_patient[patient].append((s, e))
        return sum(1 for spans in by_patient.values()
                   if same_event(self.targets, chrom, (start, end), spans))


_COHORT_LOCK = threading.Lock()
_COHORT: tuple[tuple, Cohort] | None = None


def _db_key(db: Path) -> tuple:
    parts = [str(db)]
    for suffix in ("", "-wal"):
        st = _stat(Path(str(db) + suffix))
        parts.append((st.st_size, st.st_mtime_ns) if st else None)
    return tuple(parts)


def shared_cohort(db: Path | None = None) -> Cohort | None:
    """Process-wide cohort index, rebuilt when the table or targets change."""
    global _COHORT
    from .. import config
    db = Path(db or config.CNV_RECURRENCE_DB)
    if not db.is_file():
        return None
    targets = shared_targets()
    key = (_db_key(db), id(targets))
    with _COHORT_LOCK:
        if _COHORT is not None and _COHORT[0] == key:
            return _COHORT[1]
        store = CnvRecurrence(db, readonly=True)
        try:
            cohort = Cohort(store.cohort_rows(), targets)
            # patients without any called segment still count in the denominator
            for reagent, patient in store.conn.execute("SELECT DISTINCT reagent, patient_key FROM samples"):
                cohort.add_patients(reagent, [patient])
            patients = {sid: p for sid, p in store.conn.execute("SELECT sample_id, patient_key FROM samples")}
            cohort.set_marked(store.marked_rows())
        finally:
            store.close()
        cohort.sample_patient = patients
        _COHORT = (key, cohort)
        return cohort


def _case_patient(sample_id: str, cohort: Cohort, post: Path) -> str:
    stored = cohort.sample_patient.get(sample_id)
    if stored:
        return stored
    meta = _load_json(_scoped(post, sample_id, "sample_metadata.json"))
    return snv_recurrence.patient_key(sample_id, str(meta.get("mrn") or "").strip())


def _value(cohort: Cohort, reagent: str, chrom: str, sv_type: str, start: int, end: int,
           patient: str, denominator: int, sample_id: str = "") -> dict:
    count = cohort.carriers(reagent, chrom, sv_type, start, end, patient)
    fraction = count / denominator if denominator else 0.0
    common = bool(count >= COMMON_MIN_CARRIERS and fraction >= COMMON_FRACTION - 1e-12)
    value = {"count": count, "patients": denominator, "fraction": round(fraction, 6), "common": common}
    if common:
        value["marked"] = cohort.marked_by(chrom, sv_type, start, end, sample_id)
    return value


def annotate(sample_id: str, variants: dict, *, db: Path | None = None,
             sample_dir: Path | None = None) -> dict:
    """Set ``variant["cnv_recurrence"]`` on CNV events and return the payload info.

    Values are only set when the case's reagent group has at least
    :data:`MIN_PATIENTS` other patients; ``info["merges"]`` holds the values of
    automatic merge parents (keyed by merge ID) for the frontend.
    """
    info = {"enabled": False, "group": "", "group_label": "", "patients": 0,
            "min_patients": MIN_PATIENTS, "fraction": COMMON_FRACTION,
            "min_carriers": COMMON_MIN_CARRIERS, "reason": "", "merges": {}}
    if sample_dir is None:
        from . import sample_layout
        sample_dir = sample_layout.unified_sample_dir(sample_id)
    post = Path(sample_dir) / "08_postprocessing"
    _, reason = _scope(post, sample_id)
    if reason:
        info["reason"] = reason
        return info
    reagent = reagent_group(sample_id)
    info["group"], info["group_label"] = reagent, REAGENT_LABEL.get(reagent, reagent)
    cohort = shared_cohort(db)
    if cohort is None:
        info["reason"] = "院內 CNV 頻率表尚未建立"
        return info
    patient = _case_patient(sample_id, cohort, post)
    denominator = cohort.denominator(reagent, patient)
    info["patients"] = denominator
    if denominator < MIN_PATIENTS:
        info["reason"] = f"{info['group_label']}目前 {denominator} 人，滿 {MIN_PATIENTS} 人才顯示"
        return info
    info["enabled"] = True
    for variant in variants.values():
        sv_type = str(variant.get("sv_type") or "").upper()
        start, end = _int(variant.get("POS")), _int(variant.get("END"))
        chrom = norm_chrom(variant.get("CHROM"))
        if sv_type not in ("DEL", "DUP") or start is None or end is None or not chrom:
            continue
        variant["cnv_recurrence"] = _value(cohort, reagent, chrom, sv_type, start - 1, end,
                                           patient, denominator, sample_id)
    from . import cnv_sv_merge
    for merge in cnv_sv_merge.automatic_merges(variants, "cnv"):
        members = [variants[m] for m in merge.get("member_ids") or [] if m in variants]
        if len(members) < 2:
            continue
        sv_type = str(members[0].get("sv_type") or "").upper()
        if sv_type not in ("DEL", "DUP"):
            continue
        starts = [_int(m.get("POS")) for m in members]
        ends = [_int(m.get("END")) for m in members]
        if None in starts or None in ends:
            continue
        info["merges"][merge["id"]] = _value(
            cohort, reagent, norm_chrom(members[0].get("CHROM")), sv_type,
            min(starts) - 1, max(ends), patient, denominator, sample_id)
    return info


def status(db: Path | None = None) -> dict:
    """Patients per group (for the CLI)."""
    from .. import config
    db = Path(db or config.CNV_RECURRENCE_DB)
    if not db.is_file():
        return {"exists": False, "patients": {g: 0 for g in REAGENT_GROUPS}}
    store = CnvRecurrence(db, readonly=True)
    try:
        return {"exists": True, "patients": store.group_patients(), "samples": len(store.sample_ids())}
    finally:
        store.close()
