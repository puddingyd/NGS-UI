#!/usr/bin/env python3
"""Read-only survey for the planned in-house CNV frequency (NCKUH WES gCNV).

Lists which WES cases would count, then measures how often each CNV event is
seen in other patients under several "same event" rules, so the rule and the
2% threshold can be chosen from real data before any platform code changes::

    set -a; . "$(systemctl show -p EnvironmentFiles --value ngs-ui | cut -d' ' -f1)"; set +a
    cd "$NGS_UI_HOME/NGS-UI"   # or wherever the repo checkout is
    "$NGS_UI_VENV_PYTHON" scripts/cnv_recurrence/survey.py
    "$NGS_UI_VENV_PYTHON" scripts/cnv_recurrence/survey.py --since 2026-07-15   # older PON cohort too

Cases counted: sample ID YYW／YYWE (not a ``…T`` test sample), test type WES,
NCKUH pipeline, a ``06_cnv_sv/*.cnv.annotated.tsv`` (gCNV) present, and a
secondary BAM written on/after ``--since`` (default: the 2026-11-30 alt-aware
fix), a gCNV VCF written after that BAM, and a tertiary CNV table written after
that gCNV VCF (so both the gCNV calls and the annotation come from the new
BAM).  One sample per patient (latest BAM) represents the patient.

Cases are split by capture reagent and each group gets its own frequency (a case
is compared only with patients of its own group): old reagent = 23W／23WE／
24W／24WE／25W／25WE and 26WE0001–26WE0146; new reagent = 26WE0147 onwards, all
26W (not 26WE) samples and any later year.  The gCNV PON was built from old-
reagent samples.  Each group is written to its own subfolder (``old``, ``new``)
and ``overview.md`` lists both.

Same event: same chromosome and direction (DEL/DUP); the other patient's
overlapping segments are joined first; then the shared part must be at least
X% of both sides, counted in bp inside capture targets (or in target count /
genomic bp, for comparison).  The recommended rule also counts an event as the
same when all of its captured bp lie inside the other patient's event (as
AnnotSV does for benign regions).

Writes to ``--out`` (default ``NGS_UI_HOME/cnv_recurrence/survey_<time>/``),
``overview.md`` plus one subfolder per reagent group with:

* ``report.md``, ``summary.json`` – aggregates only, no sample IDs (safe to paste back)
* ``hotspots.tsv`` – common events (coordinates, genes, counts), no sample IDs
* ``inventory.tsv``, ``events.tsv``, ``marked.tsv`` – with sample IDs, keep on the server

Read-only: no case file or table is changed.
"""
from __future__ import annotations

import argparse
import bisect
import csv
import gzip
import json
import os
import re
import statistics
import sys
import time
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from datetime import datetime, timedelta, timezone
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "backend"))

from app.services import cnv_sv_merge, host_paths  # noqa: E402
from app.services.acmg_engine import recurrence  # noqa: E402

TAIPEI = timezone(timedelta(hours=8))
# Capture reagent: 26WE0147 onwards and 26W… samples use the new reagent (user, 2026-12-14).
REAGENT_NEW_YEAR = 26
REAGENT_NEW_26WE_FROM = 147
REAGENT_GROUPS = ("old", "new")
REAGENT_LABEL = {"old": "舊試劑", "new": "新試劑"}
_REAGENT_ID = re.compile(r"^(\d{2})(WE?)(\d+)")
DEFAULT_SINCE = "2026-11-30T14:00"          # alt-aware BWA fix deployed (pipeline backups *.bak-202611301400)
RO_LEVELS = (0.3, 0.5, 0.7, 0.8)
# capin: capbp, or the event lies entirely inside the other patient's event (captured bp);
# capbp: bp inside capture targets; target: number of capture targets; bp: genomic length.
MODES = ("capin", "capbp", "target", "bp")
MODE_LABEL = {"capin": "capture bp 或完全在內", "capbp": "capture bp", "target": "target 數",
              "bp": "全長 bp"}
CONTAIN = 0.99   # "entirely inside": share of the event's captured bp covered by the other patient
PRIMARY = ("capin", 0.7, "merged")
COMPARE_RO = 0.5  # report events common at this level but not at PRIMARY
COMMON_FRACTION = 0.02
COMMON_MIN_CARRIERS = 3
MIN_PATIENTS = 100
FREQ_BINS = ((0.0, "0"), (0.005, "≤0.5%"), (0.01, "0.5–1%"), (0.02, "1–2%"),
             (0.05, "2–5%"), (0.10, "5–10%"), (1.01, ">10%"))
AF_BINS = ((None, "AnnotSV 無族群頻率"), (0.001, "<0.1%"), (0.01, "0.1–1%"),
           (0.05, "1–5%"), (1.01, "≥5%"))
REFERENCE_DIRS = ("/datalake_Intermediate/pipeline/reference/hg38",
                  "/home/datalake_Intermediate/pipeline/reference/hg38",
                  "/home/pipeline/reference/hg38")


# ── small helpers ────────────────────────────────────────────────────────
def reagent_group(sample_id: str) -> str:
    """``old``／``new`` capture reagent from the sample ID ("" for non-WES IDs)."""
    match = _REAGENT_ID.match(recurrence.base_sample_id(sample_id))
    if not match:
        return ""
    year, kind, number = int(match.group(1)), match.group(2), int(match.group(3))
    if year != REAGENT_NEW_YEAR:
        return "new" if year > REAGENT_NEW_YEAR else "old"
    if kind == "W":
        return "new"
    return "new" if number >= REAGENT_NEW_26WE_FROM else "old"


def _norm_chrom(value: str) -> str:
    text = str(value or "").strip()
    if not text:
        return ""
    return text if text.lower().startswith("chr") else "chr" + text


def _int(value) -> int | None:
    try:
        return int(float(str(value).strip()))
    except (TypeError, ValueError):
        return None


def _float(value) -> float | None:
    text = str(value or "").strip()
    if not text or text.upper() in ("NA", "."):
        return None
    try:
        return float(text)
    except ValueError:
        return None


def _load_json(path: Path) -> dict:
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    return data if isinstance(data, dict) else {}


def _scoped(directory: Path, sample_id: str, name: str) -> Path:
    prefixed = directory / f"{sample_id}.{name}"
    return prefixed if prefixed.exists() else directory / name


def _mtime(path: Path | None) -> float | None:
    if not path:
        return None
    try:
        return path.stat().st_mtime
    except OSError:
        return None


def _iso(ts: float | None) -> str:
    return datetime.fromtimestamp(ts, TAIPEI).strftime("%Y-%m-%d %H:%M") if ts else ""


def _parse_since(text: str) -> float:
    value = datetime.fromisoformat(text)
    if value.tzinfo is None:
        value = value.replace(tzinfo=TAIPEI)
    return value.timestamp()


# ── capture targets ──────────────────────────────────────────────────────
class Targets:
    """Merged capture intervals per chromosome (0-based half-open)."""

    def __init__(self, intervals: dict[str, list[tuple[int, int]]], source: str):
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

    @property
    def count(self) -> int:
        return sum(len(v) for v in self.starts.values())

    def captured_bp(self, chrom: str, start: int, end: int) -> int:
        """Bases of [start, end) inside capture targets."""
        found = self.index_range(chrom, start, end)
        if not found:
            return 0
        first, last = found
        starts, ends, cum = self.starts[chrom], self.ends[chrom], self.cum[chrom]
        total = cum[last + 1] - cum[first]
        total -= max(0, start - starts[first])
        total -= max(0, ends[last] - end)
        return max(total, 0)

    def index_range(self, chrom: str, start: int, end: int) -> tuple[int, int] | None:
        """Indices [first, last] of targets touching [start, end) or None."""
        starts = self.starts.get(chrom)
        if not starts:
            return None
        first = bisect.bisect_right(self.ends[chrom], start)
        last = bisect.bisect_left(starts, end) - 1
        return (first, last) if last >= first else None


def load_targets(path: Path) -> Targets:
    """BED (0-based) or Picard interval_list (1-based, ``@`` header)."""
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
                intervals[_norm_chrom(parts[0])].append((start, end))
    return Targets(intervals, str(path))


def default_targets() -> Path | None:
    env = (os.environ.get("NGS_UI_FLANK_RESCUE_TARGET_BED") or "").strip()
    candidates = [Path(env)] if env else []
    for ref in REFERENCE_DIRS:
        candidates.append(Path(ref) / "gcnv_pon" / "filtered.interval_list")
    for ref in REFERENCE_DIRS:
        candidates.append(Path(ref) / "Illumina_Exome_TargetedRegions_v1.2.hg38.bed")
    return next((c for c in candidates if c.is_file()), None)


# ── cases ────────────────────────────────────────────────────────────────
@dataclass
class Segment:
    id: str
    chrom: str
    start: int            # 0-based
    end: int
    sv_type: str
    cn: int | None = None
    gt: str = ""
    filter: str = ""
    qual: float | None = None
    genes: list[str] = field(default_factory=list)
    acmg: int | None = None
    b_af: float | None = None         # same-direction benign AFmax (B_loss for DEL, B_gain for DUP)
    p_same: bool = False               # overlaps P_loss (DEL) / P_gain (DUP)
    targets: tuple[int, int] | None = None
    raw_chrom: str = ""               # chromosome as written by AnnotSV (merge IDs use it)


@dataclass
class Case:
    sample_id: str
    source_id: str = ""
    status: str = "skip"
    reason: str = ""
    reagent: str = ""
    patient: str = ""
    batch: str = ""
    bam_mtime: float | None = None
    gcnv_mtime: float | None = None
    tertiary_mtime: float | None = None
    cnv_tsv: Path | None = None
    segments: list[Segment] = field(default_factory=list)
    filters: Counter = field(default_factory=Counter)
    marks: dict = field(default_factory=dict)        # variant id -> status
    manual_plp: set = field(default_factory=set)      # variant ids with reviewer CNV ACMG 4/5

    @property
    def analyzed(self) -> float | None:
        return self.bam_mtime or self.gcnv_mtime


def _genotype(fmt: str, sample: str) -> tuple[str, int | None]:
    values = dict(zip(fmt.split(":"), sample.split(":"))) if fmt and sample else {}
    return values.get("GT", ""), _int(values.get("CN"))


def read_cnv_tsv(path: Path) -> tuple[list[Segment], Counter]:
    segments: list[Segment] = []
    filters: Counter = Counter()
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
            gt, cn = _genotype(get(row, "FORMAT").strip(),
                               row[sample_idx] if 0 <= sample_idx < len(row) else "")
            if gt.replace("|", "/") in ("0", "0/0", "./.", "."):
                continue
            start, end = _int(get(row, "SV_start")), _int(get(row, "SV_end"))
            raw_chrom = get(row, "SV_chrom").strip()
            chrom = _norm_chrom(raw_chrom)
            if start is None or end is None or not chrom or end < start:
                continue
            flt = get(row, "FILTER").strip() or "."
            filters[flt] += 1
            af_col = "B_loss_AFmax" if sv_type == "DEL" else "B_gain_AFmax"
            afs = [_float(x) for x in get(row, af_col).split(";")]
            afs = [x for x in afs if x is not None]
            acmg_raw = get(row, "ACMG_class").strip()
            acmg = _int(acmg_raw.split("=", 1)[-1]) if acmg_raw else None
            p_col = "P_loss_source" if sv_type == "DEL" else "P_gain_source"
            segments.append(Segment(
                id=get(row, "AnnotSV_ID").strip(), chrom=chrom, start=start - 1, end=end,
                sv_type=sv_type, cn=cn, gt=gt, filter=flt, qual=_float(get(row, "QUAL")),
                genes=[g for g in get(row, "Gene_name").split(";") if g.strip()],
                acmg=acmg, b_af=max(afs) if afs else None,
                p_same=bool(get(row, p_col).strip()), raw_chrom=raw_chrom,
            ))
    return segments, filters


def _find_cnv_tsv(sample_dir: Path, source_id: str, sample_id: str) -> Path | None:
    folder = sample_dir / "06_cnv_sv"
    for sid in (source_id, sample_id):
        exact = folder / f"{sid}.cnv.annotated.tsv"
        if exact.is_file():
            return exact
    matches = sorted(folder.glob("*.cnv.annotated.tsv")) if folder.is_dir() else []
    return matches[0] if len(matches) == 1 else None


def inspect_case(root: Path, sample_id: str, roster, since: float) -> Case:
    from app.services.test_types import normalize_test_type

    case = Case(sample_id=sample_id)
    sample_dir = root / sample_id
    post = sample_dir / "08_postprocessing"
    if not recurrence.is_wes_sample_id(sample_id):
        case.reason = "檢體編號不在納入範圍（只收 YYW／YYWE）"
        return case
    if recurrence.is_test_sample(sample_id):
        case.reason = "測試檢體（T）"
        return case
    case.reagent = reagent_group(sample_id)
    if not post.is_dir():
        case.reason = "不是個案目錄"
        return case
    source = _load_json(_scoped(post, sample_id, "pipeline_source.json"))
    manifest = _load_json(_scoped(post, sample_id, "snv_indel.review.tsv.source.json"))
    case.source_id = str(source.get("source_sample_id") or "").strip() or recurrence.base_sample_id(sample_id)
    pipeline = str(source.get("pipeline_type") or "").lower()
    if not pipeline:
        lowered = sample_id.lower()
        pipeline = "dragen" if lowered.endswith("-dragen") else (
            "nckuh" if lowered.endswith(("-nckuh", "-inhouse")) else "")
    if pipeline == "dragen":
        case.reason = "DRAGEN（不在第一階段）"
        return case
    test_type = normalize_test_type(str(manifest.get("test_type") or source.get("seq_type") or ""),
                                    sample_id=sample_id, default="")
    if test_type != "WES":
        case.reason = f"非 WES（{test_type or '未知'}）"
        return case
    case.cnv_tsv = _find_cnv_tsv(sample_dir, case.source_id, sample_id)
    if not case.cnv_tsv:
        case.reason = "沒有 06 cnv.annotated.tsv（未跑 gCNV）"
        return case

    vcf = str(source.get("source_vcf_path") or "").strip()
    input_dir = None
    if vcf:
        vcf_path = Path(host_paths.localize(vcf))
        input_dir = vcf_path.parents[1] if vcf_path.parent.name == "04_snv_indel" else vcf_path.parent
        case.batch = input_dir.parent.name
        src = case.source_id
        case.bam_mtime = _mtime(input_dir / "02_alignment" / f"{src}.aligned.sorted.bam")
        case.gcnv_mtime = _mtime(input_dir / "05_cnv_sv" / f"{src}.gcnv.vcf.gz")

    meta = _load_json(_scoped(post, sample_id, "sample_metadata.json"))
    mrn = str(meta.get("mrn") or "").strip() or recurrence._roster_mrn(roster, sample_id, case.source_id)
    case.patient = recurrence.patient_key(sample_id, mrn)
    status = meta.get("status") if isinstance(meta.get("status"), dict) else {}
    for vid, value in status.items():
        flags = {p.strip() for p in str(value or "").split(",")}
        if flags & {"1", "2", "C"}:
            case.marks[str(vid)] = ",".join(sorted(flags - {""}))
    edits = meta.get("edits") if isinstance(meta.get("edits"), dict) else {}
    for vid, edit in edits.items():
        if isinstance(edit, dict) and str(edit.get("ACMG_class_sv") or "").strip() in ("4", "5"):
            case.manual_plp.add(str(vid))

    if input_dir is None:
        case.reason = "pipeline_source 沒有二級 VCF 路徑，無法判斷分析日期"
        return case
    if case.analyzed is None:
        case.reason = "找不到二級 BAM 與 gCNV VCF，無法判斷分析日期"
        return case
    if case.analyzed < since:
        case.reason = "二級分析早於截止日（alt-aware 修正前）"
        return case
    # The gCNV calls and the tertiary annotation must both come from this BAM:
    # a resumed batch can leave a new BAM next to an old gCNV VCF, and the
    # tertiary CNV table may still be the one built from the old gCNV.
    if case.gcnv_mtime is None:
        case.reason = "找不到二級 gCNV VCF"
        return case
    if case.bam_mtime is not None and case.gcnv_mtime < case.bam_mtime:
        case.reason = "gCNV 早於 BAM（gCNV 還沒用新的 BAM 重跑）"
        return case
    case.tertiary_mtime = _mtime(case.cnv_tsv)
    if case.tertiary_mtime is None or case.tertiary_mtime < case.gcnv_mtime:
        case.reason = "三級 CNV 註解早於二級 gCNV（三級還沒重跑）"
        return case
    try:
        case.segments, case.filters = read_cnv_tsv(case.cnv_tsv)
    except OSError as exc:
        case.reason = f"讀不到 CNV TSV（{exc.__class__.__name__}）"
        return case
    case.status = "ok"
    case.reason = "納入"
    return case


# ── events and matching ──────────────────────────────────────────────────
@dataclass
class Event:
    id: str
    case: Case
    chrom: str
    start: int
    end: int
    sv_type: str
    members: list[Segment]
    targets: tuple[int, int] | None = None

    @property
    def genes(self) -> list[str]:
        out: list[str] = []
        for seg in self.members:
            out += [g for g in seg.genes if g not in out]
        return out

    @property
    def acmg(self) -> int | None:
        values = [s.acmg for s in self.members if s.acmg is not None]
        return max(values) if values else None

    @property
    def b_af(self) -> float | None:
        values = [s.b_af for s in self.members if s.b_af is not None]
        return max(values) if values else None

    @property
    def p_same(self) -> bool:
        return any(s.p_same for s in self.members)

    @property
    def homozygous(self) -> bool:
        return self.sv_type == "DEL" and any(s.cn == 0 for s in self.members)


def build_events(case: Case, merged: bool, targets: Targets | None) -> list[Event]:
    by_id = {s.id: s for s in case.segments}
    events: list[Event] = []
    used: set[str] = set()
    if merged:
        variants = {s.id: {"id": s.id, "CHROM": s.raw_chrom or s.chrom, "sv_type": s.sv_type,
                           "POS": s.start + 1, "END": s.end} for s in case.segments}
        for merge in cnv_sv_merge.automatic_merges(variants, "cnv"):
            members = [by_id[m] for m in merge["member_ids"] if m in by_id]
            if len(members) < 2:
                continue
            used.update(s.id for s in members)
            events.append(Event(merge["id"], case, members[0].chrom, min(s.start for s in members),
                                max(s.end for s in members), members[0].sv_type, members))
    for seg in case.segments:
        if seg.id not in used:
            events.append(Event(seg.id, case, seg.chrom, seg.start, seg.end, seg.sv_type, [seg]))
    if targets:
        for event in events:
            event.targets = targets.index_range(event.chrom, event.start, event.end)
    return events


def _union_length(ranges: list[tuple[int, int]], closed: bool) -> list[tuple[int, int]]:
    merged: list[list[int]] = []
    for start, end in sorted(ranges):
        touch = start <= merged[-1][1] + (1 if closed else 0) if merged else False
        if touch:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    return [(s, e) for s, e in merged]


def captured_shares(targets: Targets, chrom: str, query: tuple[int, int],
                    others: list[tuple[int, int]]) -> tuple[int, int, int]:
    """(captured bp of query, of the union of others, shared)."""
    union = _union_length(others, closed=False)
    q_size = targets.captured_bp(chrom, *query)
    o_size = sum(targets.captured_bp(chrom, s, e) for s, e in union)
    shared = 0
    for start, end in union:
        lo, hi = max(start, query[0]), min(end, query[1])
        if hi > lo:
            shared += targets.captured_bp(chrom, lo, hi)
    return q_size, o_size, shared


def captured_reciprocal(targets: Targets, chrom: str, query: tuple[int, int],
                        others: list[tuple[int, int]]) -> float | None:
    """Reciprocal overlap counting only bases inside capture targets; None when
    either side covers no target base."""
    q_size, o_size, shared = captured_shares(targets, chrom, query, others)
    if q_size <= 0 or o_size <= 0:
        return None
    return min(shared / q_size, shared / o_size)


def captured_inside(targets: Targets, chrom: str, query: tuple[int, int],
                    others: list[tuple[int, int]]) -> float | None:
    """Share of the query's captured bp covered by the others; None without captured bp."""
    q_size, o_size, shared = captured_shares(targets, chrom, query, others)
    if q_size <= 0 or o_size <= 0:
        return None
    return shared / q_size


def bp_inside(query: tuple[int, int], others: list[tuple[int, int]]) -> float:
    size = query[1] - query[0]
    if size <= 0:
        return 0.0
    shared = sum(max(0, min(e, query[1]) - max(s, query[0]))
                 for s, e in _union_length(others, closed=False))
    return shared / size


def reciprocal(query: tuple[int, int], others: list[tuple[int, int]], closed: bool) -> float:
    """min(shared/query, shared/union of others); closed=True for target index ranges."""
    union = _union_length(others, closed)
    width = (lambda s, e: e - s + 1) if closed else (lambda s, e: e - s)
    q_size = width(*query)
    o_size = sum(width(s, e) for s, e in union)
    shared = 0
    for start, end in union:
        lo, hi = max(start, query[0]), min(end, query[1])
        if (hi >= lo) if closed else (hi > lo):
            shared += width(lo, hi)
    if q_size <= 0 or o_size <= 0:
        return 0.0
    return min(shared / q_size, shared / o_size)


class Cohort:
    """Representative segments of every patient, indexed by (chrom, type)."""

    def __init__(self, cases: list[Case], targets: Targets | None):
        self.targets = targets
        self.patients = {c.patient for c in cases}
        self.index: dict[tuple[str, str], list[tuple[int, int, str, Segment]]] = defaultdict(list)
        for case in cases:
            for seg in case.segments:
                if targets and seg.targets is None:
                    seg.targets = targets.index_range(seg.chrom, seg.start, seg.end)
                self.index[(seg.chrom, seg.sv_type)].append((seg.start, seg.end, case.patient, seg))
        self.starts: dict[tuple[str, str], list[int]] = {}
        self.max_len: dict[tuple[str, str], int] = {}
        for key, items in self.index.items():
            items.sort(key=lambda x: x[0])
            self.starts[key] = [x[0] for x in items]
            self.max_len[key] = max(x[1] - x[0] for x in items)

    def overlaps(self, event: Event) -> dict[str, list[Segment]]:
        """Other patients' same-direction segments overlapping the event (bp)."""
        key = (event.chrom, event.sv_type)
        items = self.index.get(key) or []
        if not items:
            return {}
        lo = bisect.bisect_left(self.starts[key], event.start - self.max_len[key])
        hi = bisect.bisect_left(self.starts[key], event.end)
        out: dict[str, list[Segment]] = defaultdict(list)
        for start, end, patient, seg in items[lo:hi]:
            if end > event.start and patient != event.case.patient:
                out[patient].append(seg)
        return out

    def match(self, event: Event) -> dict[str, tuple]:
        """patient -> (bp RO, target-count RO, capture-bp RO, bp inside, capture-bp inside);
        the capture values are None when either side covers no capture target."""
        result = {}
        for patient, segs in self.overlaps(event).items():
            spans = [(s.start, s.end) for s in segs]
            bp = reciprocal((event.start, event.end), spans, closed=False)
            tgt = None
            ranges = [s.targets for s in segs if s.targets]
            if self.targets and event.targets and ranges:
                tgt = reciprocal(event.targets, ranges, closed=True)
            cap = cap_in = None
            if self.targets:
                cap = captured_reciprocal(self.targets, event.chrom, (event.start, event.end), spans)
                cap_in = captured_inside(self.targets, event.chrom, (event.start, event.end), spans)
            result[patient] = (bp, tgt, cap, bp_inside((event.start, event.end), spans), cap_in)
        return result


def carriers(matches: dict[str, tuple], mode: str, ro: float) -> set[str]:
    out = set()
    for patient, (bp, tgt, cap, bp_in, cap_in) in matches.items():
        if mode == "capin":
            value, inside = (cap, cap_in) if cap is not None else (bp, bp_in)
            if value >= ro - 1e-9 or inside >= CONTAIN - 1e-9:
                out.add(patient)
            continue
        value = {"bp": bp, "target": tgt, "capbp": cap}[mode]
        if value is None:
            value = bp
        if value >= ro - 1e-9:
            out.add(patient)
    return out


def is_common(count: int, denominator: int) -> bool:
    return (denominator > 0 and count >= COMMON_MIN_CARRIERS
            and count / denominator >= COMMON_FRACTION - 1e-12)


def freq_bin(value: float) -> str:
    if value <= 0:
        return "0"
    for upper, label in FREQ_BINS[1:]:
        if value <= upper:
            return label
    return FREQ_BINS[-1][1]


def af_bin(value: float | None) -> str:
    if value is None:
        return AF_BINS[0][1]
    for upper, label in AF_BINS[1:]:
        if value < upper:
            return label
    return AF_BINS[-1][1]


# ── main analysis ────────────────────────────────────────────────────────
def scan_cases(root: Path, *, since: float, roster, samples=None, progress=None) -> list[Case]:
    ids = list(samples) if samples else sorted(
        p.name for p in root.iterdir() if p.is_dir() and not p.name.startswith((".", "_")))
    cases = []
    for i, sid in enumerate(ids, 1):
        if progress and (i % 100 == 0 or i == len(ids)):
            progress(f"盤點 {i}/{len(ids)}")
        cases.append(inspect_case(root, sid, roster, since))
    return cases


def analyse(root: Path, *, since: float, targets: Targets | None, roster, samples=None,
            progress=None, group: str | None = None) -> dict:
    cases = scan_cases(root, since=since, roster=roster, samples=samples, progress=progress)
    return analyse_cases(cases, targets, group=group)


def analyse_cases(all_cases: list[Case], targets: Targets | None, *, group: str | None = None) -> dict:
    """Frequencies within one reagent group (``None``: every case together)."""
    cases = [c for c in all_cases if group is None or c.reagent == group]
    included = [c for c in cases if c.status == "ok"]
    by_patient: dict[str, list[Case]] = defaultdict(list)
    for case in included:
        by_patient[case.patient].append(case)
    reps = [max(group, key=lambda c: (c.analyzed or 0, c.sample_id)) for group in by_patient.values()]
    rep_ids = {c.sample_id for c in reps}
    cohort = Cohort(reps, targets)
    denominator = max(len(cohort.patients) - 1, 0)

    rules = [(mode, ro, merge) for merge in ("merged", "segment") for mode in MODES
             for ro in RO_LEVELS]
    results = {"rules": {}}
    for merge in ("merged", "segment"):
        evaluated = []
        for case in included:
            for event in build_events(case, merge == "merged", targets):
                matches = cohort.match(event)
                evaluated.append((event, matches))
        for mode in MODES:
            for ro in RO_LEVELS:
                rule = (mode, ro, merge)
                rows = [(event, carriers(m, mode, ro)) for event, m in evaluated
                        if event.case.sample_id in rep_ids]
                results["rules"][rule] = summarise_rule(rows, denominator)
        if merge == PRIMARY[2]:
            results["primary_evaluated"] = evaluated
    results.update(cases=cases, included=included, reps=reps, cohort=cohort,
                   denominator=denominator, rule_order=rules, group=group)
    return results


def summarise_rule(rows, denominator: int) -> dict:
    bins = Counter()
    per_case_common = Counter()
    per_case_total = Counter()
    common = 0
    common_acmg45 = 0
    common_p_same = 0
    for event, found in rows:
        count = len(found)
        frac = count / denominator if denominator else 0.0
        bins[freq_bin(frac)] += 1
        per_case_total[event.case.sample_id] += 1
        if is_common(count, denominator):
            common += 1
            per_case_common[event.case.sample_id] += 1
            if event.acmg in (4, 5):
                common_acmg45 += 1
            if event.p_same:
                common_p_same += 1
    case_counts = [per_case_common.get(sid, 0) for sid in per_case_total] or [0]
    return {
        "events": len(rows),
        "common": common,
        "common_fraction": round(common / len(rows), 4) if rows else 0.0,
        "common_annotsv_4_5": common_acmg45,
        "common_p_same": common_p_same,
        "per_case_common_median": statistics.median(case_counts),
        "per_case_common_max": max(case_counts),
        "frequency_bins": {label: bins.get(label, 0) for _, label in FREQ_BINS},
    }


def hotspots(evaluated, rep_ids: set[str], denominator: int, batches: dict[str, str],
             targets: Targets | None = None) -> list[dict]:
    """Cluster common events (primary rule) into hotspots, most frequent first."""
    mode, ro, _ = PRIMARY
    common = []
    for event, matches in evaluated:
        if event.case.sample_id not in rep_ids:
            continue
        found = carriers(matches, mode, ro)
        if is_common(len(found), denominator):
            common.append((len(found), event, found))
    common.sort(key=lambda x: (-x[0], x[1].chrom, x[1].start))
    taken = [False] * len(common)
    out = []
    for i, (count, event, found) in enumerate(common):
        if taken[i]:
            continue
        members = [(event, found)]
        taken[i] = True
        for j in range(i + 1, len(common)):
            if taken[j]:
                continue
            other = common[j][1]
            if other.chrom != event.chrom or other.sv_type != event.sv_type:
                continue
            value = None
            if targets is not None:
                value = captured_reciprocal(targets, event.chrom, (event.start, event.end),
                                            [(other.start, other.end)])
            if value is None:
                value = reciprocal((event.start, event.end), [(other.start, other.end)], closed=False)
            if value >= COMPARE_RO:
                members.append((other, common[j][2]))
                taken[j] = True
        events = [m[0] for m in members]
        patients = {e.case.patient for e in events} | set().union(*(m[1] for m in members))
        batch_counts = Counter(batches.get(p, "") for p in patients)
        top_batch, top_n = batch_counts.most_common(1)[0] if batch_counts else ("", 0)
        genes: list[str] = []
        for e in events:
            genes += [g for g in e.genes if g not in genes]
        acmg = Counter(str(e.acmg) if e.acmg is not None else "NA" for e in events)
        b_afs = [e.b_af for e in events if e.b_af is not None]
        out.append({
            "chrom": event.chrom,
            "start": int(statistics.median(e.start for e in events)) + 1,
            "end": int(statistics.median(e.end for e in events)),
            "type": event.sv_type,
            "carriers_max": count,
            "frequency": round(count / denominator, 4) if denominator else 0.0,
            "patients_in_cluster": len(patients),
            "homozygous_del": sum(1 for e in events if e.homozygous),
            "targets_median": int(statistics.median(
                (e.targets[1] - e.targets[0] + 1) if e.targets else 0 for e in events)),
            "genes": ";".join(genes[:10]) + (f";…(+{len(genes) - 10})" if len(genes) > 10 else ""),
            "annotsv_class": ",".join(f"{k}:{v}" for k, v in sorted(acmg.items())),
            "b_afmax": max(b_afs) if b_afs else None,
            "p_same_direction": any(e.p_same for e in events),
            "top_batch_share": round(top_n / len(patients), 2) if patients else 0.0,
            "batch_concentrated": len(patients) >= 3 and top_n / len(patients) >= 0.5,
        })
    return out


def threshold_gap(evaluated, rep_ids: set[str], denominator: int, limit: int = 40,
                  loose_rule: tuple[str, float] | None = None,
                  strict_rule: tuple[str, float] | None = None) -> tuple[int, list[dict]]:
    """Events common under loose_rule (default: primary mode at COMPARE_RO) but not under
    strict_rule (default: primary).  Returns (number of events, one row per distinct
    region, largest first)."""
    loose_rule = loose_rule or (PRIMARY[0], COMPARE_RO)
    strict_rule = strict_rule or (PRIMARY[0], PRIMARY[1])
    gap = []
    for event, matches in evaluated:
        if event.case.sample_id not in rep_ids:
            continue
        loose = len(carriers(matches, *loose_rule))
        strict = len(carriers(matches, *strict_rule))
        if is_common(loose, denominator) and not is_common(strict, denominator):
            gap.append((event, loose, strict))
    gap.sort(key=lambda x: (-x[1], x[0].chrom, x[0].start))
    rows, shown = [], []
    for event, loose, strict in gap:
        if any(e.chrom == event.chrom and e.sv_type == event.sv_type and e.start < event.end
               and event.start < e.end for e in shown):
            continue
        shown.append(event)
        t = event.targets[1] - event.targets[0] + 1 if event.targets else 0
        rows.append({"event": f"{event.chrom}:{event.start + 1}-{event.end}", "type": event.sv_type,
                     "targets": t, "genes": ";".join(event.genes[:6]),
                     "loose": loose, "strict": strict})
        if len(rows) >= limit:
            break
    return len(gap), rows


def marked_rows(evaluated, included: list[Case], denominator: int) -> list[dict]:
    """Reviewer-marked (1/2/C) or reviewer P/LP CNVs and their frequency under each rule."""
    by_case: dict[str, list[tuple[Event, dict]]] = defaultdict(list)
    for event, matches in evaluated:
        by_case[event.case.sample_id].append((event, matches))
    out = []
    for case in included:
        wanted = dict(case.marks)
        for vid in case.manual_plp:
            wanted.setdefault(vid, "")
        if not wanted:
            continue
        for event, matches in by_case.get(case.sample_id, []):
            ids = {event.id} | {s.id for s in event.members}
            hit = [vid for vid in wanted if vid in ids]
            if not hit:
                continue
            row = {
                "sample_id": case.sample_id, "event": f"{event.chrom}:{event.start + 1}-{event.end}",
                "type": event.sv_type, "genes": ";".join(event.genes[:6]),
                "status": ";".join(sorted({wanted[v] for v in hit if wanted[v]})),
                "manual_plp": any(v in case.manual_plp for v in hit),
                "annotsv_class": event.acmg,
            }
            n = len(carriers(matches, PRIMARY[0], PRIMARY[1]))
            row["primary"], row["primary_common"] = n, is_common(n, denominator)
            for mode in MODES:
                for ro in RO_LEVELS:
                    n = len(carriers(matches, mode, ro))
                    row[f"{mode}{int(ro * 100)}"] = n
                    row[f"{mode}{int(ro * 100)}_common"] = is_common(n, denominator)
            out.append(row)
    return out


def consistency(evaluated, rep_ids: set[str], denominator: int) -> dict:
    mode, ro, _ = PRIMARY
    table: dict[str, dict] = {label: {"events": 0, "common": 0, "freqs": []} for _, label in AF_BINS}
    for event, matches in evaluated:
        if event.case.sample_id not in rep_ids:
            continue
        n = len(carriers(matches, mode, ro))
        row = table[af_bin(event.b_af)]
        row["events"] += 1
        row["common"] += int(is_common(n, denominator))
        row["freqs"].append(n / denominator if denominator else 0.0)
    return {label: {"events": row["events"], "common": row["common"],
                    "median_frequency": round(statistics.median(row["freqs"]), 4) if row["freqs"] else None}
            for label, row in table.items()}


# ── output ───────────────────────────────────────────────────────────────
def _pct(value) -> str:
    return f"{value * 100:.1f}%" if isinstance(value, (int, float)) else "—"


def write_outputs(out: Path, res: dict, *, since_text: str, targets: Targets | None) -> dict:
    out.mkdir(parents=True, exist_ok=True)
    cases, included, reps = res["cases"], res["included"], res["reps"]
    denominator = res["denominator"]
    rep_ids = {c.sample_id for c in reps}
    evaluated = res.get("primary_evaluated", [])
    batches = {c.patient: c.batch for c in reps}
    spots = hotspots(evaluated, rep_ids, denominator, batches, targets)
    marked = marked_rows(evaluated, included, denominator)
    cons = consistency(evaluated, rep_ids, denominator)
    res["threshold_gap"] = threshold_gap(evaluated, rep_ids, denominator)
    res["inside_only"] = threshold_gap(evaluated, rep_ids, denominator,
                                       loose_rule=(PRIMARY[0], PRIMARY[1]),
                                       strict_rule=("capbp", PRIMARY[1]))

    reasons = Counter(c.reason for c in cases)
    candidates = [c for c in cases if c.cnv_tsv]
    month = Counter(_iso(c.analyzed)[:7] or "未知" for c in candidates)
    batch_rows = defaultdict(lambda: {"cases": 0, "included": 0, "first": None, "last": None})
    for c in candidates:
        row = batch_rows[c.batch or "（未知）"]
        row["cases"] += 1
        row["included"] += int(c.status == "ok")
        for key, pick in (("first", min), ("last", max)):
            if c.analyzed:
                row[key] = c.analyzed if row[key] is None else pick(row[key], c.analyzed)
    filters = Counter()
    for c in reps:
        filters.update(c.filters)
    event_counts = [len(c.segments) for c in reps] or [0]
    bam_missing = sum(1 for c in candidates if c.bam_mtime is None and c.gcnv_mtime)
    marked_common = sum(1 for r in marked if r["primary_common"])
    primary = res["rules"][PRIMARY]

    summary = {
        "generated_at": _iso(time.time()),
        "group": res.get("group"),
        "since": since_text,
        "targets": {"source": targets.source if targets else None, "intervals": targets.count if targets else 0},
        "cases_scanned": len(cases),
        "wes_cnv_cases": len(candidates),
        "included_cases": len(included),
        "patients": len(rep_ids),
        "denominator": denominator,
        "threshold_usable": denominator >= MIN_PATIENTS,
        "reasons": dict(reasons.most_common()),
        "bam_missing_used_gcnv_date": bam_missing,
        "analysis_month": dict(sorted(month.items())),
        "events_per_patient": {"median": statistics.median(event_counts), "max": max(event_counts),
                               "total": sum(event_counts)},
        "filters": dict(filters.most_common()),
        "rules": {f"{m}_{int(r * 100)}_{g}": v for (m, r, g), v in res["rules"].items()},
        "primary_rule": f"{PRIMARY[0]}_{int(PRIMARY[1] * 100)}_{PRIMARY[2]}",
        "consistency_with_annotsv_af": cons,
        "marked": {"events": len(marked), "common_primary": marked_common},
        "hotspots": len(spots),
    }
    (out / "summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")

    with open(out / "hotspots.tsv", "w", encoding="utf-8", newline="") as handle:
        cols = ["chrom", "start", "end", "type", "carriers_max", "frequency", "patients_in_cluster",
                "homozygous_del", "targets_median", "genes", "annotsv_class", "b_afmax",
                "p_same_direction", "top_batch_share", "batch_concentrated"]
        writer = csv.DictWriter(handle, cols, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(spots)

    with open(out / "inventory.tsv", "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["sample_id", "source_id", "reagent", "status", "reason", "patient_is_mrn",
                         "representative", "batch", "bam_mtime", "gcnv_mtime", "tertiary_mtime", "events", "cnv_tsv"])
        for c in cases:
            if not c.cnv_tsv and c.reason.startswith(("檢體編號", "測試", "不是個案")):
                continue
            writer.writerow([c.sample_id, c.source_id, c.reagent, c.status, c.reason,
                             c.patient.startswith("mrn:"),
                             c.sample_id in rep_ids, c.batch, _iso(c.bam_mtime), _iso(c.gcnv_mtime),
                             _iso(c.tertiary_mtime),
                             len(c.segments), c.cnv_tsv or ""])

    with open(out / "events.tsv", "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        head = ["sample_id", "representative", "event_id", "chrom", "start", "end", "type", "segments",
                "targets", "genes", "annotsv_class", "b_afmax", "p_same_direction", "cn"]
        head += [f"{m}{int(r * 100)}" for m in MODES for r in RO_LEVELS] + ["any_overlap"]
        writer.writerow(head)
        for event, matches in evaluated:
            t = event.targets[1] - event.targets[0] + 1 if event.targets else 0
            row = [event.case.sample_id, event.case.sample_id in rep_ids, event.id, event.chrom,
                   event.start + 1, event.end, event.sv_type, len(event.members), t,
                   ";".join(event.genes[:10]), event.acmg if event.acmg is not None else "",
                   event.b_af if event.b_af is not None else "", event.p_same,
                   ",".join(str(s.cn) for s in event.members if s.cn is not None)]
            row += [len(carriers(matches, m, r)) for m in MODES for r in RO_LEVELS]
            row.append(len(matches))
            writer.writerow(row)

    with open(out / "marked.tsv", "w", encoding="utf-8", newline="") as handle:
        cols = ["sample_id", "event", "type", "genes", "status", "manual_plp", "annotsv_class"]
        cols += [f"{m}{int(r * 100)}" for m in MODES for r in RO_LEVELS]
        writer = csv.DictWriter(handle, cols, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(marked)

    (out / "report.md").write_text(render_report(summary, res, spots, marked, batch_rows),
                                   encoding="utf-8")
    return summary


def render_report(summary: dict, res: dict, spots: list[dict], marked: list[dict], batch_rows) -> str:
    group = summary.get("group")
    title = "# CNV 院內頻率盤點（NCKUH WES gCNV，唯讀）"
    if group:
        title = f"# CNV 院內頻率盤點：{REAGENT_LABEL.get(group, group)}（NCKUH WES gCNV，唯讀）"
    lines = [title, "",
             f"產生時間 {summary['generated_at']}；納入二級 BAM 日期 ≥ {summary['since']}（台北時間），且 gCNV 與三級 CNV 註解都在 BAM 之後重跑。", "",
             "## 1. 個案", "",
             f"- 掃描資料夾 {summary['cases_scanned']}，有 gCNV CNV 檔的 WES 個案 {summary['wes_cnv_cases']}，"
             f"納入 {summary['included_cases']}（{summary['patients']} 位病人），母數（扣本人）{summary['denominator']}。",
             f"- 母數{'已' if summary['threshold_usable'] else '未'}達 {MIN_PATIENTS} 人"
             + ("" if summary["threshold_usable"] else "，上線後這一群先不顯示院內頻率") + "。",
             f"- 沒有 BAM、改用 gCNV VCF 日期判斷：{summary['bam_missing_used_gcnv_date']} 例。",
             f"- 每位病人事件數：中位數 {summary['events_per_patient']['median']}、最多 "
             f"{summary['events_per_patient']['max']}、共 {summary['events_per_patient']['total']}。",
             f"- Capture target：{summary['targets']['source'] or '（找不到，只用 bp）'}"
             f"（{summary['targets']['intervals']} 段）。", "",
             "略過原因：", "", "| 原因 | 個案數 |", "| --- | --- |"]
    lines += [f"| {k} | {v} |" for k, v in summary["reasons"].items()]
    lines += ["", "二級分析月份（有 CNV 檔者）：", "", "| 月份 | 個案數 |", "| --- | --- |"]
    lines += [f"| {k} | {v} |" for k, v in summary["analysis_month"].items()]
    lines += ["", "二級批次：", "", "| 批次 | 有 CNV 檔 | 納入 | 最早 | 最晚 |", "| --- | --- | --- | --- | --- |"]
    for name, row in sorted(batch_rows.items(), key=lambda x: (x[1]["last"] or 0), reverse=True):
        lines.append(f"| {name} | {row['cases']} | {row['included']} | {_iso(row['first'])} | {_iso(row['last'])} |")
    lines += ["", "FILTER（納入病人的事件）：" + "、".join(f"{k} {v}" for k, v in summary["filters"].items()), "",
              "## 2. 同一事件規則比較", "",
              f"院內常見＝其他病人中帶有同一事件 ≥{COMMON_FRACTION:.0%} 且 ≥{COMMON_MIN_CARRIERS} 人。"
              f"capin＝capture 範圍內 bp 相互重疊，或整個事件（capture 範圍內 ≥{CONTAIN:.0%}）落在對方事件內"
              "（與 AnnotSV 判斷良性區的方式相同；建議）；"
              "capbp＝只計 capture 範圍內的 bp；target＝以 capture target 個數；bp＝以全長；"
              "merged＝先依畫面規則自動合併。百分比是相互重疊門檻（兩邊共同部分各占自己的比例都要達到）。"
              "沒有落在 capture 範圍的事件改用全長 bp。", "",
              "| 規則 | 事件數 | 院內常見 | 比例 | 每人常見中位數 | 每人最多 | 其中 AnnotSV 4/5 | 其中與致病區同方向 |",
              "| --- | --- | --- | --- | --- | --- | --- | --- |"]
    for rule in res["rule_order"]:
        r = res["rules"][rule]
        name = f"{rule[0]} {int(rule[1] * 100)}% {rule[2]}" + ("（建議）" if rule == PRIMARY else "")
        lines.append(f"| {name} | {r['events']} | {r['common']} | {_pct(r['common_fraction'])} | "
                     f"{r['per_case_common_median']} | {r['per_case_common_max']} | {r['common_annotsv_4_5']} | "
                     f"{r['common_p_same']} |")
    lines += ["", "院內頻率分布（建議規則，每個事件）：", "", "| 頻率 | 事件數 |", "| --- | --- |"]
    lines += [f"| {k} | {v} |" for k, v in res["rules"][PRIMARY]["frequency_bins"].items()]
    gap_n, gap_rows = res.get("threshold_gap", (0, []))
    lines += ["", f"### {int(COMPARE_RO * 100)}% 算常見、{int(PRIMARY[1] * 100)}% 不算的事件", "",
              f"在 {PRIMARY[0]} {PRIMARY[2]} 下，相互重疊 {int(COMPARE_RO * 100)}% 時是院內常見、"
              f"提高到 {int(PRIMARY[1] * 100)}% 後不是的事件共 {gap_n} 個（同一區域只列一次，前 40）。"
              "請看這些是真的同一個常見 CNV（應該算常見），還是只是部分重疊的不同事件。", ""]
    if gap_rows:
        lines += [f"| 位置 | 類型 | target | 基因 | {int(COMPARE_RO * 100)}% 帶有者 | {int(PRIMARY[1] * 100)}% 帶有者 |",
                  "| --- | --- | --- | --- | --- | --- |"]
        lines += [f"| {r['event']} | {r['type']} | {r['targets']} | {r['genes']} | {r['loose']} | {r['strict']} |"
                  for r in gap_rows]
    in_n, in_rows = res.get("inside_only", (0, []))
    lines += ["", f"### 只因「完全在對方事件內」才算常見的事件", "",
              f"在建議規則下是院內常見、只用 capbp {int(PRIMARY[1] * 100)}% 相互重疊時不是的事件共 {in_n} 個"
              "（同一區域只列一次，前 40）。這些通常是常見大缺失中的一小段；請看有沒有不該隱藏的。", ""]
    if in_rows:
        lines += ["| 位置 | 類型 | target | 基因 | 建議規則帶有者 | 只看相互重疊帶有者 |",
                  "| --- | --- | --- | --- | --- | --- |"]
        lines += [f"| {r['event']} | {r['type']} | {r['targets']} | {r['genes']} | {r['loose']} | {r['strict']} |"
                  for r in in_rows]
    lines += ["", "## 3. 與 AnnotSV 族群頻率（同方向 B_loss／B_gain AFmax）比較", "",
              "| AnnotSV AFmax | 事件數 | 院內常見 | 院內頻率中位數 |", "| --- | --- | --- | --- |"]
    for label, row in summary["consistency_with_annotsv_af"].items():
        lines.append(f"| {label} | {row['events']} | {row['common']} | {_pct(row['median_frequency'])} |")
    lines += ["", f"## 4. 院內常見熱點（建議規則，共 {len(spots)} 個，列前 50）", "",
              "| 位置 | 類型 | 帶有者 | 頻率 | 純合缺失 | target | 基因 | AnnotSV class | AFmax | 致病區同向 | 批次集中 |",
              "| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |"]
    for s in spots[:50]:
        lines.append(f"| {s['chrom']}:{s['start']}-{s['end']} | {s['type']} | {s['carriers_max']} | "
                     f"{_pct(s['frequency'])} | {s['homozygous_del']} | {s['targets_median']} | {s['genes']} | "
                     f"{s['annotsv_class']} | {s['b_afmax'] if s['b_afmax'] is not None else '—'} | "
                     f"{'是' if s['p_same_direction'] else ''} | "
                     f"{('是（' + _pct(s['top_batch_share']) + '）') if s['batch_concentrated'] else ''} |")
    lines += ["", "## 5. 判讀者標記的 CNV", "",
              f"判讀者標 1／2／C 或手動改為 P／LP 的 CNV 共 {len(marked)} 個；在建議規則下會被標院內常見的有 "
              f"{summary['marked']['common_primary']} 個（這些不會被隱藏，但會顯示標籤）。明細在 marked.tsv（含檢體編號，只留伺服器）。", ""]
    if marked:
        lines += ["| 位置 | 類型 | 基因 | 狀態 | 手動 P/LP | 建議規則帶有者 | 其他規則（capbp 50/70/80%、bp 50%） |",
                  "| --- | --- | --- | --- | --- | --- | --- |"]
        for r in marked:
            lines.append(f"| {r['event']} | {r['type']} | {r['genes']} | {r['status']} | "
                         f"{'是' if r['manual_plp'] else ''} | {r['primary']}{'（常見）' if r['primary_common'] else ''} | "
                         f"{r['capbp50']}／{r['capbp70']}／{r['capbp80']}／{r['bp50']} |")
    lines += ["", "## 6. 限制", "",
              "- 只看 NCKUH WES gCNV；分析日期以二級 BAM 的修改時間判斷，gCNV VCF 須晚於 BAM、三級 CNV 檔須晚於 gCNV VCF。",
              "- 同一病人多個檢體只取最新一個；沒有 MRN 的個案以檢體編號合併。",
              "- 性染色體未依性別分開計算。",
              f"- 熱點把建議規則下的常見事件中，capture 範圍內相互重疊 ≥{COMPARE_RO:.0%} 者歸為一群，座標為中位數。", ""]
    return "\n".join(lines)


def render_overview(cases: list[Case], summaries: dict, since_text: str) -> str:
    """Both reagent groups side by side (aggregates only)."""
    lines = ["# CNV 院內頻率盤點：舊試劑／新試劑", "",
             f"納入二級 BAM 日期 ≥ {since_text}（台北時間），且 gCNV 與三級 CNV 註解都在 BAM 之後重跑。"
             f"兩群各自計算頻率，母數各自要達 {MIN_PATIENTS} 人才顯示。", "",
             "舊試劑：23W／23WE／24W／24WE／25W／25WE、26WE0001–26WE0146；"
             "新試劑：26WE0147 以後、26W 開頭（不含 26WE）與之後年份。目前 gCNV PON 用舊試劑建立。", "",
             "| | 有 CNV 檔 | 納入 | 病人 | 母數 | 達 " + str(MIN_PATIENTS) + " 人 | 院內常見事件 | 每人事件中位數 | 每人常見中位數 |",
             "| --- | --- | --- | --- | --- | --- | --- | --- | --- |"]
    for group, summary in summaries.items():
        primary = summary["rules"][summary["primary_rule"]]
        lines.append(
            f"| {REAGENT_LABEL[group]} | {summary['wes_cnv_cases']} | {summary['included_cases']} | "
            f"{summary['patients']} | {summary['denominator']} | {'是' if summary['threshold_usable'] else '否'} | "
            f"{primary['common']}/{primary['events']}（{_pct(primary['common_fraction'])}） | "
            f"{summary['events_per_patient']['median']} | {primary['per_case_common_median']} |")
    waiting = Counter()
    for c in cases:
        if c.reagent and c.cnv_tsv and c.status != "ok":
            waiting[(c.reagent, c.reason)] += 1
    if waiting:
        lines += ["", "有 CNV 檔但未納入（等重跑）：", "", "| 試劑 | 原因 | 個案數 |", "| --- | --- | --- |"]
        for (group, reason), n in sorted(waiting.items(), key=lambda x: (x[0][0] != "old", -x[1])):
            lines.append(f"| {REAGENT_LABEL[group]} | {reason} | {n} |")
    other = Counter(c.reason for c in cases if not c.reagent)
    if other:
        lines += ["", "不在兩群內：" + "、".join(f"{k} {v}" for k, v in other.most_common())]
    return "\n".join(lines) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--root", type=Path, default=None, help="tertiary output root (default: service setting)")
    ap.add_argument("--since", default=DEFAULT_SINCE,
                    help=f"count cases whose secondary BAM is on/after this time, Taipei (default {DEFAULT_SINCE})")
    ap.add_argument("--targets", type=Path, default=None,
                    help="capture targets: BED or gCNV interval_list (default: gcnv_pon/filtered.interval_list, "
                         "then Illumina Exome v1.2 BED)")
    ap.add_argument("--sample", action="append", default=[], help="limit to these case folders (testing)")
    ap.add_argument("--out", type=Path, default=None,
                    help="output directory (default NGS_UI_HOME/cnv_recurrence/survey_<time>)")
    args = ap.parse_args(argv)

    root = args.root
    out = args.out
    if root is None or out is None:
        from app import config
        root = root or Path(config.PIPELINE_OUT_ROOT)
        out = out or Path(config.NGS_UI_HOME) / "cnv_recurrence" / (
            "survey_" + datetime.now(TAIPEI).strftime("%Y%m%d_%H%M%S"))
    target_path = args.targets or default_targets()
    targets = load_targets(target_path) if target_path else None
    roster = recurrence.load_roster()
    since = _parse_since(args.since)

    started = time.time()
    cases = scan_cases(root, since=since, roster=roster, samples=args.sample or None,
                       progress=lambda text: print(f"\r{text}", end="", file=sys.stderr, flush=True))
    print(file=sys.stderr)
    summaries = {}
    for group in REAGENT_GROUPS:
        res = analyse_cases(cases, targets, group=group)
        summary = write_outputs(out / group, res, since_text=args.since, targets=targets)
        summaries[group] = summary
        primary = summary["rules"][summary["primary_rule"]]
        print(f"{REAGENT_LABEL[group]}：納入 {summary['included_cases']} 例、{summary['patients']} 位病人"
              f"（母數 {summary['denominator']}）；建議規則下院內常見事件 {primary['common']}/{primary['events']}"
              f"（{_pct(primary['common_fraction'])}），每人中位數 {primary['per_case_common_median']}；"
              f"判讀者標記被標常見 {summary['marked']['common_primary']} 個。")
    (out / "overview.md").write_text(render_overview(cases, summaries, args.since), encoding="utf-8")
    print(f"報告：{out / 'overview.md'}、{out}/old/report.md、{out}/new/report.md（可貼回對話）；"
          f"含檢體編號的明細在各資料夾的 inventory.tsv、events.tsv、marked.tsv。 耗時 {time.time() - started:.0f} 秒。")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
