"""Manual 院內常見 lists kept by administrators (v10.145).

Two lists, shared by every host in ``DATA_ROOT/inhouse_common_lists.json``:

* ``common`` (院內常見清單): variants the callers miss in many BAMs (often
  indels in repeats), so the automatic in-house frequencies undercount them.
  A listed variant is treated as level-2 院內常見: badge, hidden on the main
  screen (only a reviewer 1/2/C brings it back) and −8 ranking points, with
  no exemption.
* ``keep`` (不扣分清單): variants that really are common and pathogenic in
  our population; they are never penalised or hidden as 院內常見.

A variant is on at most one list (adding it to one list removes it from the
other).  Variant keys are stored in the shortest form (common suffix, then
common prefix removed, as ``bcftools norm`` does for the alleles), so the
same indel written with a different anchor base still matches.  Only the
ranking changes; the ACMG class, the tier and the rule engine do not.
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
LIST_LABEL = {"common": "院內常見清單", "keep": "不扣分清單"}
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


def _empty() -> dict:
    return {"schema": 1, "revision": 0, "common": {}, "keep": {}, "history": []}


def _read_file() -> dict:
    try:
        data = json.loads(path().read_text(encoding="utf-8"))
    except FileNotFoundError:
        return _empty()
    if not isinstance(data, dict):
        raise ValueError(f"{path()} 格式錯誤")
    out = _empty()
    out.update({k: data.get(k, out[k]) for k in out})
    for name in LISTS:
        if not isinstance(out[name], dict):
            out[name] = {}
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
    return f"{data.get('revision', 0)}:{len(data['common'])}:{len(data['keep'])}"


def membership(variant_id) -> tuple[str, dict] | None:
    """(list name, entry) for a variant on one of the lists, else None."""
    try:
        key = normalize_key(variant_id)
    except ValueError:
        return None
    data = load()
    for name in LISTS:
        entry = data[name].get(key)
        if isinstance(entry, dict):
            return name, entry
    return None


def view() -> dict:
    data = load()
    lists = {}
    for name in LISTS:
        rows = [{"key": key, **entry} for key, entry in data[name].items() if isinstance(entry, dict)]
        rows.sort(key=lambda r: str(r.get("added_at") or ""), reverse=True)
        lists[name] = rows
    return {"revision": data.get("revision", 0), "lists": lists, "labels": LIST_LABEL,
            "history": list(reversed(data.get("history") or []))[:100]}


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


def add(name: str, variant_id, *, user: str, note: str = "", gene: str = "", hgvs: str = "") -> dict:
    if name not in LISTS:
        raise ValueError("清單只能是 common 或 keep")
    key = normalize_key(variant_id)
    entry = {"variant_id": str(variant_id).strip(), "gene": _clean(gene, 40), "hgvs": _clean(hgvs, 200),
             "note": _clean(note, NOTE_LIMIT), "added_by": user, "added_at": _now()}

    def change(data):
        moved_from = None
        for other in LISTS:
            if other != name and key in data[other]:
                data[other].pop(key)
                moved_from = other
        previous = data[name].get(key)
        if isinstance(previous, dict) and not moved_from:
            entry["added_by"], entry["added_at"] = previous.get("added_by"), previous.get("added_at")
            entry["updated_by"], entry["updated_at"] = user, _now()
            for field in ("gene", "hgvs"):
                entry[field] = entry[field] or previous.get(field, "")
        data[name][key] = entry
        return {"at": _now(), "by": user, "action": "update" if previous and not moved_from else "add",
                "list": name, "key": key, "moved_from": moved_from, "note": entry["note"]}

    return {"key": key, "list": name, "entry": entry, "event": _update(change)}


def remove(name: str, variant_id, *, user: str) -> dict:
    if name not in LISTS:
        raise ValueError("清單只能是 common 或 keep")
    key = normalize_key(variant_id)

    def change(data):
        if key not in data[name]:
            raise KeyError(key)
        data[name].pop(key)
        return {"at": _now(), "by": user, "action": "remove", "list": name, "key": key}

    return {"key": key, "list": name, "event": _update(change)}
