"""Manual 院內常見 lists kept by administrators (v10.145; WES／WGS split v10.146).

Two lists, shared by every host in ``DATA_ROOT/inhouse_common_lists.json``,
each kept separately for WES and for WGS cases (WGS includes TITAN-WGS),
because many artefacts (indels in homopolymers) are common only in one
assay:

* ``common`` (院內常見清單): variants the callers miss in many BAMs, or
  artefacts common in our data.  A listed variant is treated as level-2
  院內常見 in cases of that assay: badge, hidden on the main screen (only a
  reviewer 1/2/C brings it back) and −8 ranking points, with no exemption.
* ``keep`` (真實致病變異清單): variants that really are common and
  pathogenic in our population (for example NOTCH3 c.1630C>T); they are never
  penalised or hidden as 院內常見.

Within one assay a variant is on at most one list (adding it to one list
removes it from the other).  Variant keys are stored in the shortest form
(common suffix, then common prefix removed, as ``bcftools norm`` does for the
alleles), so the same indel written with a different anchor base still
matches.  Only the ranking changes; the ACMG class, the tier and the rule
engine do not.

File layout (schema 2)::

    {"schema": 2, "revision": n,
     "common": {"wes": {key: entry}, "wgs": {key: entry}},
     "keep":   {"wes": {...}, "wgs": {...}}, "history": [...]}

Schema 1 (one dict per list, used by every case) is read as the same entries
in both WES and WGS.
"""
from __future__ import annotations

import fcntl
import json
import os
import re
import tempfile
import threading
from datetime import datetime, timezone
from pathlib import Path

from ..config import DATA_ROOT

LISTS = ("common", "keep")
SEQS = ("wes", "wgs")
LIST_LABEL = {"common": "院內常見清單", "keep": "真實致病變異清單"}
SEQ_LABEL = {"wes": "WES", "wgs": "WGS"}
HISTORY_LIMIT = 500
NOTE_LIMIT = 500

_VARIANT_RE = re.compile(r"^(?:chr)?([0-9]{1,2}|[XYxy]|MT|mt|M|m)-(\d+)-([ACGTNacgtn]+)-([ACGTNacgtn]+)$")
_LOCK = threading.Lock()
_CACHE: dict = {"stamp": None, "data": None}


def path() -> Path:
    return Path(os.environ.get("NGS_UI_INHOUSE_COMMON_LISTS") or DATA_ROOT / "inhouse_common_lists.json")


def normalize_key(value) -> str:
    """``chrN-pos-REF-ALT`` in the shortest form; ValueError when not a small variant."""
    match = _VARIANT_RE.match(str(value or "").strip())
    if not match:
        raise ValueError("variant 必須是 chr-pos-ref-alt")
    chrom, pos, ref, alt = match.groups()
    chrom = chrom.upper()
    chrom = "M" if chrom in ("MT", "M") else chrom
    if chrom.isdigit():
        chrom = str(int(chrom))
    pos, ref, alt = int(pos), ref.upper(), alt.upper()
    if ref == alt:
        raise ValueError("REF 與 ALT 相同")
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    return f"chr{chrom}-{pos}-{ref}-{alt}"


def seq_for(test_type) -> str:
    """'wes' for WES cases, 'wgs' for WGS and TITAN-WGS."""
    return "wes" if str(test_type or "").strip().upper().startswith("WES") else "wgs"


def parse_seqs(value) -> tuple[str, ...]:
    """'wes' / 'wgs' / 'both' (or a list of them) → tuple of assays."""
    items = value if isinstance(value, (list, tuple)) else [value]
    out = []
    for item in items:
        text = str(item or "").strip().lower()
        for seq in (SEQS if text in ("both", "all") else (text,)):
            if seq not in SEQS:
                raise ValueError("seq 只能是 wes、wgs 或 both")
            if seq not in out:
                out.append(seq)
    if not out:
        raise ValueError("請指定 WES 或 WGS")
    return tuple(out)


def _empty() -> dict:
    return {"schema": 2, "revision": 0, "common": {s: {} for s in SEQS},
            "keep": {s: {} for s in SEQS}, "history": []}


def _per_seq(value, legacy: bool) -> dict:
    if not isinstance(value, dict):
        return {s: {} for s in SEQS}
    if legacy:
        flat = {k: v for k, v in value.items() if isinstance(v, dict)}
        return {s: dict(flat) for s in SEQS}
    return {s: dict(value.get(s)) if isinstance(value.get(s), dict) else {} for s in SEQS}


def _read_file() -> dict:
    try:
        data = json.loads(path().read_text(encoding="utf-8"))
    except FileNotFoundError:
        return _empty()
    if not isinstance(data, dict):
        raise ValueError(f"{path()} 格式錯誤")
    legacy = int(data.get("schema") or 1) < 2
    out = _empty()
    out["revision"] = data.get("revision", 0)
    out["history"] = data.get("history") or []
    for name in LISTS:
        out[name] = _per_seq(data.get(name), legacy)
    return out


def load() -> dict:
    """Current lists (cached until the file changes); empty lists when the file cannot be read."""
    try:
        st = path().stat()
        stamp = (st.st_mtime_ns, st.st_size, st.st_ino)
    except OSError:
        stamp = None
    with _LOCK:
        if _CACHE["data"] is not None and _CACHE["stamp"] == stamp:
            return _CACHE["data"]
    try:
        data = _read_file() if stamp else _empty()
    except (OSError, ValueError) as exc:
        print(f"[inhouse-common] list unreadable {path()}: {type(exc).__name__}: {exc}", flush=True)
        data = _empty()
    with _LOCK:
        _CACHE.update(stamp=stamp, data=data)
    return data


def signature() -> str:
    data = load()
    sizes = ":".join(str(len(data[n][s])) for n in LISTS for s in SEQS)
    return f"{data.get('revision', 0)}:{sizes}"


def lists_for(seq: str) -> tuple[dict, dict]:
    """(院內常見清單, 真實致病變異清單) entries for one assay."""
    data = load()
    return data["common"].get(seq) or {}, data["keep"].get(seq) or {}


def membership(variant_id, seq: str | None = None):
    """With ``seq``: (list name, entry) or None.  Without: {list: {seq: entry}}."""
    try:
        key = normalize_key(variant_id)
    except ValueError:
        return None
    data = load()
    if seq is not None:
        for name in LISTS:
            entry = data[name].get(seq, {}).get(key)
            if isinstance(entry, dict):
                return name, entry
        return None
    return {name: {s: data[name][s][key] for s in SEQS if isinstance(data[name][s].get(key), dict)}
            for name in LISTS}


def view() -> dict:
    """Rows per list, one per variant, with the WES / WGS entries under ``seqs``."""
    data = load()
    lists = {}
    for name in LISTS:
        rows: dict[str, dict] = {}
        for seq in SEQS:
            for key, entry in data[name][seq].items():
                if not isinstance(entry, dict):
                    continue
                row = rows.setdefault(key, {"key": key, "gene": "", "hgvs": "", "seqs": {}})
                row["gene"] = row["gene"] or entry.get("gene", "")
                row["hgvs"] = row["hgvs"] or entry.get("hgvs", "")
                row["seqs"][seq] = {f: entry.get(f) for f in
                                    ("note", "added_by", "added_at", "updated_by", "updated_at")}
        ordered = sorted(rows.values(), reverse=True, key=lambda r: max(
            str(e.get("updated_at") or e.get("added_at") or "") for e in r["seqs"].values()))
        lists[name] = ordered
    return {"revision": data.get("revision", 0), "lists": lists, "labels": LIST_LABEL,
            "seq_labels": SEQ_LABEL, "history": list(reversed(data.get("history") or []))[:100]}


def _write(data: dict) -> None:
    target = path()
    target.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(prefix=".inhouse_common_lists.", dir=str(target.parent))
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            json.dump(data, fh, ensure_ascii=False, indent=1)
            fh.flush()
            os.fsync(fh.fileno())
        os.chmod(tmp, 0o664)
        os.replace(tmp, target)
    except BaseException:
        Path(tmp).unlink(missing_ok=True)
        raise


def _update(change) -> dict:
    target = path()
    target.parent.mkdir(parents=True, exist_ok=True)
    lock = target.with_name(target.name + ".lock")
    with open(lock, "a") as handle:
        fcntl.flock(handle, fcntl.LOCK_EX)
        data = _read_file()
        event = change(data)
        if event:
            data["revision"] = int(data.get("revision") or 0) + 1
            data["history"] = (list(data.get("history") or []) + [event])[-HISTORY_LIMIT:]
            _write(data)
    with _LOCK:
        _CACHE.update(stamp=None, data=None)
    return event or {}


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _clean(value, limit: int) -> str:
    return " ".join(str(value or "").split())[:limit]


def add(name: str, variant_id, *, user: str, seqs=("wes", "wgs"), note: str = "", gene: str = "",
        hgvs: str = "") -> dict:
    if name not in LISTS:
        raise ValueError("清單只能是 common 或 keep")
    key = normalize_key(variant_id)
    seqs = parse_seqs(seqs)
    base = {"variant_id": str(variant_id).strip(), "gene": _clean(gene, 40), "hgvs": _clean(hgvs, 200),
            "note": _clean(note, NOTE_LIMIT), "added_by": user, "added_at": _now()}

    def change(data):
        moved_from, updated = {}, []
        for seq in seqs:
            entry = dict(base)
            for other in LISTS:
                if other != name and key in data[other][seq]:
                    data[other][seq].pop(key)
                    moved_from[seq] = other
            previous = data[name][seq].get(key)
            if isinstance(previous, dict) and seq not in moved_from:
                entry["added_by"], entry["added_at"] = previous.get("added_by"), previous.get("added_at")
                entry["updated_by"], entry["updated_at"] = user, _now()
                for field in ("gene", "hgvs"):
                    entry[field] = entry[field] or previous.get(field, "")
                updated.append(seq)
            data[name][seq][key] = entry
        action = "update" if len(updated) == len(seqs) else "add"
        return {"at": _now(), "by": user, "action": action, "list": name, "key": key,
                "seqs": list(seqs), "moved_from": moved_from or None, "note": base["note"]}

    return {"key": key, "list": name, "seqs": list(seqs), "entry": base, "event": _update(change)}


def remove(name: str, variant_id, *, user: str, seqs=("wes", "wgs")) -> dict:
    """Remove from the given assays; KeyError when it is on none of them."""
    if name not in LISTS:
        raise ValueError("清單只能是 common 或 keep")
    key = normalize_key(variant_id)
    seqs = parse_seqs(seqs)
    removed: list[str] = []

    def change(data):
        for seq in seqs:
            if key in data[name][seq]:
                data[name][seq].pop(key)
                removed.append(seq)
        if not removed:
            raise KeyError(key)
        return {"at": _now(), "by": user, "action": "remove", "list": name, "key": key, "seqs": removed}

    return {"key": key, "list": name, "seqs": removed, "event": _update(change)}
