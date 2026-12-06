"""ClinVar variant names for variants VEP gives no HGVSc.

VEP writes no HGVSc for upstream / downstream / intergenic consequences, but
HGVS numbers nucleotides 5′ of the start codon as ``c.-N`` (and 3′ of the stop
as ``c.*N``) even beyond the annotated transcript, so ClinVar often names such
variants (TH ``NM_199292.3(TH):c.-70G>A``).  When a SNV card has no c. and its
ClinVar Variation ID has such a name, the card shows the ClinVar name in the
usual ``GENE:NM_…:c.…`` form instead of a bare transcript.

Source: ClinVar ``variant_summary.txt.gz`` (weekly copy in ``CLINVAR_LATEST_DIR``).  Only names whose c. part is ``c.-…`` or ``c.*…`` are
kept (a few hundred thousand rows), in ``CLINVAR_LATEST_DIR/clinvar_names.sqlite``
(env ``NGS_UI_CLINVAR_NAMES_DB``).  Rebuilt by the weekly ClinVar update and
``scripts/build_clinvar_names.py``.  A missing table changes nothing.
"""
from __future__ import annotations

import csv
import gzip
import os
import re
import sqlite3
import tempfile
import threading
from pathlib import Path
from typing import Iterable

SCHEMA = 1
NAME_RE = re.compile(r"^(N[MR]_\d+(?:\.\d+)?)\(([^)]+)\):(c\.[-*][^\s]+)")
_MISSING = {"", ".", "-", "NA", "N/A"}
_LOCK = threading.Lock()
_CACHE: dict = {"sig": None, "rows": {}}


def db_path() -> Path:
    env = os.environ.get("NGS_UI_CLINVAR_NAMES_DB")
    if env:
        return Path(env)
    from .. import config  # noqa: PLC0415
    return Path(config.CLINVAR_LATEST_DIR) / "clinvar_names.sqlite"


VARIANT_SUMMARY_URL = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz"


def default_variant_summary() -> Path:
    """Weekly copy beside the ClinVar latest VCF (kept apart from the ACMG
    reference copy in ``ACMG_REFS_DIR/raw`` so validation inputs never move)."""
    return db_path().parent / "variant_summary.txt.gz"


def parse_name(name: str) -> tuple[str, str, str] | None:
    """``NM_199292.3(TH):c.-70G>A (p.?)`` -> (NM_199292.3, TH, c.-70G>A)."""
    match = NAME_RE.match((name or "").strip())
    return match.groups() if match else None


def iter_names(variant_summary: Path) -> Iterable[tuple[str, str, str, str]]:
    opener = gzip.open if str(variant_summary).endswith((".gz", ".bgz")) else open
    seen: set[str] = set()
    with opener(variant_summary, "rt", encoding="utf-8", errors="replace", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)
        header[0] = header[0].lstrip("#")
        col = {name: i for i, name in enumerate(header)}
        vid_i, name_i = col["VariationID"], col["Name"]
        for row in reader:
            if len(row) <= max(vid_i, name_i):
                continue
            vid = row[vid_i].strip()
            if not vid or vid in seen:
                continue
            parsed = parse_name(row[name_i])
            if parsed:
                seen.add(vid)
                yield (vid, *parsed)


def build(variant_summary: Path, out: Path | None = None) -> dict:
    """Write the name table atomically; returns counts."""
    out = Path(out or db_path())
    out.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(prefix=out.name + ".", suffix=".tmp", dir=out.parent)
    os.close(fd)
    tmp = Path(tmp_name)
    count = 0
    try:
        with sqlite3.connect(tmp) as con:
            con.executescript(
                "PRAGMA journal_mode=OFF; PRAGMA synchronous=OFF;"
                "CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT NOT NULL);"
                "CREATE TABLE names (variation_id TEXT PRIMARY KEY, transcript TEXT NOT NULL,"
                " gene TEXT NOT NULL, hgvs_c TEXT NOT NULL) WITHOUT ROWID;"
            )
            batch = []
            for record in iter_names(Path(variant_summary)):
                batch.append(record)
                if len(batch) >= 20000:
                    con.executemany("INSERT OR IGNORE INTO names VALUES (?,?,?,?)", batch)
                    count += len(batch)
                    batch.clear()
            if batch:
                con.executemany("INSERT OR IGNORE INTO names VALUES (?,?,?,?)", batch)
                count += len(batch)
            st = Path(variant_summary).stat()
            con.executemany("INSERT INTO meta VALUES (?,?)", [
                ("schema", str(SCHEMA)), ("source", str(variant_summary)),
                ("source_size", str(st.st_size)), ("source_mtime_ns", str(st.st_mtime_ns)),
                ("names", str(count)),
            ])
        os.chmod(tmp, 0o664)
        os.replace(tmp, out)
    finally:
        tmp.unlink(missing_ok=True)
    _CACHE["sig"] = None
    return {"names": count, "db": str(out)}


def is_current(variant_summary: Path, out: Path | None = None) -> bool:
    out = Path(out or db_path())
    try:
        st = Path(variant_summary).stat()
        with sqlite3.connect(f"file:{out}?mode=ro", uri=True) as con:
            meta = dict(con.execute("SELECT key, value FROM meta"))
    except (OSError, sqlite3.Error):
        return False
    return (meta.get("schema") == str(SCHEMA) and meta.get("source_size") == str(st.st_size)
            and meta.get("source_mtime_ns") == str(st.st_mtime_ns))


def lookup(variation_ids: Iterable[str]) -> dict[str, tuple[str, str, str]]:
    """Variation ID -> (transcript, gene, c.) for the ids that have a name."""
    ids = {str(v).strip() for v in variation_ids if str(v or "").strip() not in _MISSING}
    path = db_path()
    try:
        st = path.stat()
    except OSError:
        return {}
    sig = (str(path), st.st_size, st.st_mtime_ns)
    with _LOCK:
        if _CACHE["sig"] != sig:
            _CACHE.update(sig=sig, rows={})
        rows = _CACHE["rows"]
        todo = sorted(i for i in ids if i not in rows)
        if todo:
            try:
                with sqlite3.connect(f"file:{path}?mode=ro", uri=True) as con:
                    for start in range(0, len(todo), 500):
                        chunk = todo[start:start + 500]
                        found = {r[0]: r[1:] for r in con.execute(
                            f"SELECT variation_id, transcript, gene, hgvs_c FROM names "
                            f"WHERE variation_id IN ({','.join('?' * len(chunk))})", chunk)}
                        for vid in chunk:
                            rows[vid] = found.get(vid)
            except sqlite3.Error:
                return {}
        return {vid: rows[vid] for vid in ids if rows.get(vid)}


def _missing(value) -> bool:
    text = str(value or "").strip()
    return text in _MISSING or ":" in text and text.rsplit(":", 1)[1].strip() in _MISSING


def _variation_ids(v: dict) -> list[str]:
    return [str(v.get(key) or "").strip() for key in
            ("clinvar_variation_id_old", "clinvar_variation_id", "clinvar_latest_variation_id")]


def _apply(target: dict, transcript: str, gene: str, hgvs_c: str, hgvs_p: str) -> None:
    target["HGVS_C"] = f"{transcript}:{hgvs_c}"
    target["refseq_transcript"] = transcript
    target["transcript"] = transcript
    target["HGVS"] = ":".join(p for p in (gene, transcript, hgvs_c, hgvs_p) if p)
    target["hgvs_from_clinvar"] = True


def fill_missing_hgvs(variants: dict) -> int:
    """Replace a missing c. with the ClinVar name; returns the number filled."""
    wanted = {vid: _variation_ids(v) for vid, v in (variants or {}).items()
              if isinstance(v, dict) and not v.get("specialized") and _missing(v.get("HGVS_C"))}
    if not wanted:
        return 0
    names = lookup(i for ids in wanted.values() for i in ids)
    if not names:
        return 0
    filled = 0
    for vid, ids in wanted.items():
        name = next((names[i] for i in ids if i in names), None)
        if not name:
            continue
        transcript, gene, hgvs_c = name
        v = variants[vid]
        hgvs_p = str(v.get("HGVS_P") or "").strip()
        hgvs_p = "" if _missing(hgvs_p) else hgvs_p.split(":", 1)[-1]
        # The c. is relative to ClinVar's transcript, so its gene is shown.
        _apply(v, transcript, gene, hgvs_c, hgvs_p)
        for option in v.get("transcript_options") or []:
            if option.get("key") == v.get("selected_transcript_key") or (
                    _missing(option.get("HGVS_C")) and option.get("gene_symbol") == gene):
                _apply(option, transcript, gene, hgvs_c, "")
        filled += 1
    return filled
