"""ClinVar variant names for variants VEP gives no HGVSc.

VEP writes no HGVSc for upstream / downstream / intergenic consequences, but
HGVS numbers nucleotides 5′ of the start codon as ``c.-N`` (and 3′ of the stop
as ``c.*N``) even beyond the annotated transcript, so ClinVar often names such
variants (TH ``NM_199292.3(TH):c.-70G>A``).  When a SNV card has no c. and its
ClinVar Variation ID has such a name, the card shows the ClinVar name in the
usual ``GENE:NM_…:c.…`` form instead of a bare transcript.

Source: ClinVar ``variant_summary.txt.gz`` (weekly copy in ``CLINVAR_LATEST_DIR``).  Only names whose c. part is ``c.-…`` or ``c.*…`` are
kept (about 110 000 rows), in ``CLINVAR_LATEST_DIR/clinvar_names.sqlite``
(env ``NGS_UI_CLINVAR_NAMES_DB``).  Rebuilt by the weekly ClinVar update and
``scripts/build_clinvar_names.py``.  A missing table changes nothing.

ClinVar names some such variants only genomically (TH c.-70G>A is
``NC_000011.10:g.2171856C>T``).  For those the c. is computed from the MANE
transcript structure (table ``mane_tx``, from the MANE Ensembl GTF used by the
ACMG references): upstream ``c.-(5′UTR exonic length + distance to the
transcript start)``, downstream ``c.*(3′UTR exonic length + distance past the
transcript end)``; single-nucleotide substitutions only.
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

SCHEMA = 2
NAME_RE = re.compile(r"^(N[MR]_\d+(?:\.\d+)?)\(([^)]+)\):(c\.[-*][^\s]+)")
_MISSING = {"", ".", "-", "NA", "N/A"}
_LOCK = threading.Lock()
_CACHE: dict = {"sig": None, "rows": {}, "tx": {}}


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


def default_mane_gtf() -> Path | None:
    """Newest MANE Ensembl GTF downloaded for the ACMG references."""
    from .. import config  # noqa: PLC0415
    gtfs = sorted(Path(config.ACMG_REFS_DIR).joinpath("raw").glob("MANE.GRCh38.v*.ensembl_genomic.gtf.gz"))
    return gtfs[-1] if gtfs else None


def _attr(text: str, key: str) -> str:
    match = re.search(key + r'\s+"([^"]*)"', text)
    return match.group(1) if match else ""


def parse_mane_gtf(path: Path) -> list[tuple]:
    """(enst, gene, nm, chrom, strand, tx_start, tx_end, utr5, utr3) per transcript.

    UTR lengths count exonic bases outside the coding span (CDS plus the stop
    codon, which Ensembl GTFs list separately)."""
    opener = gzip.open if str(path).endswith((".gz", ".bgz")) else open
    tx: dict[str, dict] = {}
    with opener(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] not in ("transcript", "exon", "CDS", "stop_codon"):
                continue
            enst = _attr(f[8], "transcript_id").split(".")[0]
            if not enst.startswith("ENST"):
                continue
            rec = tx.setdefault(enst, {"exons": [], "coding": [], "gene": "", "nm": ""})
            span = (int(f[3]), int(f[4]))
            if f[2] == "transcript":
                nm = re.search(r"RefSeq:(N[MR]_\d+(?:\.\d+)?)", f[8])
                rec.update(chrom=f[0].removeprefix("chr"), strand=f[6], span=span,
                           gene=_attr(f[8], "gene_name"), nm=nm.group(1) if nm else "")
            elif f[2] == "exon":
                rec["exons"].append(span)
                rec.setdefault("chrom", f[0].removeprefix("chr"))
                rec.setdefault("strand", f[6])
            else:
                rec["coding"].append(span)

    def overlap(spans, lo, hi):
        return sum(max(0, min(e, hi) - max(s, lo) + 1) for s, e in spans)

    rows = []
    for enst, rec in tx.items():
        if not rec["exons"] or not rec["coding"]:
            continue
        start = min(s for s, _ in rec["exons"])
        end = max(e for _, e in rec["exons"])
        c_lo = min(s for s, _ in rec["coding"])
        c_hi = max(e for _, e in rec["coding"])
        left = overlap(rec["exons"], start, c_lo - 1)
        right = overlap(rec["exons"], c_hi + 1, end)
        utr5, utr3 = (right, left) if rec["strand"] == "-" else (left, right)
        rows.append((enst, rec["gene"], rec["nm"], rec["chrom"], rec["strand"], start, end, utr5, utr3))
    return rows


_COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")


def flank_hgvs_c(tx: dict, pos: int, ref: str, alt: str) -> str | None:
    """c.-N / c.*N for a substitution outside the transcript, else None."""
    if len(ref) != 1 or len(alt) != 1 or ref.upper() not in "ACGT" or alt.upper() not in "ACGT":
        return None
    start, end, minus = tx["tx_start"], tx["tx_end"], tx["strand"] == "-"
    if pos < start:
        prefix, n = ("*", tx["utr3"]) if minus else ("-", tx["utr5"])
        n += start - pos
    elif pos > end:
        prefix, n = ("-", tx["utr5"]) if minus else ("*", tx["utr3"])
        n += pos - end
    else:
        return None
    if minus:
        ref, alt = ref.translate(_COMPLEMENT), alt.translate(_COMPLEMENT)
    return f"c.{prefix}{n}{ref.upper()}>{alt.upper()}"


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


def _file_sig(path: Path | None) -> str:
    if not path:
        return ""
    st = Path(path).stat()
    return f"{Path(path).name}:{st.st_size}:{st.st_mtime_ns}"


def build(variant_summary: Path, out: Path | None = None, mane_gtf: Path | None = None) -> dict:
    """Write the name table (and the MANE flank table when a GTF is given)."""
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
                "CREATE TABLE mane_tx (enst TEXT PRIMARY KEY, gene TEXT NOT NULL, nm TEXT NOT NULL,"
                " chrom TEXT NOT NULL, strand TEXT NOT NULL, tx_start INTEGER NOT NULL,"
                " tx_end INTEGER NOT NULL, utr5 INTEGER NOT NULL, utr3 INTEGER NOT NULL) WITHOUT ROWID;"
            )
            mane_rows = parse_mane_gtf(Path(mane_gtf)) if mane_gtf else []
            con.executemany("INSERT OR IGNORE INTO mane_tx VALUES (?,?,?,?,?,?,?,?,?)", mane_rows)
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
                ("names", str(count)), ("mane_gtf", _file_sig(mane_gtf)),
                ("mane_transcripts", str(len(mane_rows))),
            ])
        os.chmod(tmp, 0o664)
        os.replace(tmp, out)
    finally:
        tmp.unlink(missing_ok=True)
    _CACHE["sig"] = None
    return {"names": count, "mane_transcripts": len(mane_rows), "db": str(out)}


def is_current(variant_summary: Path, out: Path | None = None, mane_gtf: Path | None = None) -> bool:
    out = Path(out or db_path())
    try:
        st = Path(variant_summary).stat()
        with sqlite3.connect(f"file:{out}?mode=ro", uri=True) as con:
            meta = dict(con.execute("SELECT key, value FROM meta"))
    except (OSError, sqlite3.Error):
        return False
    try:
        mane_sig = _file_sig(mane_gtf)
    except OSError:
        return False
    return (meta.get("schema") == str(SCHEMA) and meta.get("source_size") == str(st.st_size)
            and meta.get("source_mtime_ns") == str(st.st_mtime_ns) and meta.get("mane_gtf", "") == mane_sig)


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
            _CACHE.update(sig=sig, rows={}, tx={})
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


def mane_transcripts(ensts: Iterable[str]) -> dict[str, dict]:
    """Unversioned ENST -> MANE structure (rows of ``mane_tx``)."""
    ids = {str(e).split(".")[0] for e in ensts if str(e or "").startswith("ENST")}
    path = db_path()
    try:
        st = path.stat()
    except OSError:
        return {}
    sig = (str(path), st.st_size, st.st_mtime_ns)
    keys = ("enst", "gene", "nm", "chrom", "strand", "tx_start", "tx_end", "utr5", "utr3")
    with _LOCK:
        if _CACHE["sig"] != sig:
            _CACHE.update(sig=sig, rows={}, tx={})
        cache = _CACHE["tx"]
        todo = sorted(i for i in ids if i not in cache)
        if todo:
            try:
                with sqlite3.connect(f"file:{path}?mode=ro", uri=True) as con:
                    for start in range(0, len(todo), 500):
                        chunk = todo[start:start + 500]
                        found = {r[0]: dict(zip(keys, r)) for r in con.execute(
                            f"SELECT {','.join(keys)} FROM mane_tx "
                            f"WHERE enst IN ({','.join('?' * len(chunk))})", chunk)}
                        for enst in chunk:
                            cache[enst] = found.get(enst)
            except sqlite3.Error:
                return {}
        return {e: cache[e] for e in ids if cache.get(e)}


def _missing(value) -> bool:
    text = str(value or "").strip()
    return text in _MISSING or ":" in text and text.rsplit(":", 1)[1].strip() in _MISSING


def _variation_ids(v: dict) -> list[str]:
    return [str(v.get(key) or "").strip() for key in
            ("clinvar_variation_id_old", "clinvar_variation_id", "clinvar_latest_variation_id")]


def _apply(target: dict, transcript: str, gene: str, hgvs_c: str, hgvs_p: str, source: str = "clinvar") -> None:
    target["HGVS_C"] = f"{transcript}:{hgvs_c}"
    target["refseq_transcript"] = transcript
    target["transcript"] = transcript
    target["HGVS"] = ":".join(p for p in (gene, transcript, hgvs_c, hgvs_p) if p)
    target["hgvs_from_clinvar"] = source == "clinvar"
    target["hgvs_source"] = source


def _computed_name(v: dict, mane: dict[str, dict]) -> tuple[str, str, str] | None:
    """(transcript, gene, c.) from the MANE structure of the shown transcript
    (or another MANE option of the same gene)."""
    options = [v] + [o for o in v.get("transcript_options") or [] if o.get("gene_symbol") == v.get("gene_symbol")]
    for option in options:
        tx = mane.get(str(option.get("ensembl_transcript") or option.get("transcript") or "").split(".")[0])
        if not tx:
            continue
        chrom = str(v.get("CHROM") or "").removeprefix("chr")
        try:
            pos = int(v.get("POS"))
        except (TypeError, ValueError):
            return None
        if chrom != tx["chrom"]:
            continue
        hgvs_c = flank_hgvs_c(tx, pos, str(v.get("REF") or ""), str(v.get("ALT") or ""))
        if hgvs_c:
            nm = str(option.get("refseq_transcript") or "").strip() or tx["nm"] or tx["enst"]
            return nm, option.get("gene_symbol") or tx["gene"], hgvs_c
    return None


def fill_missing_hgvs(variants: dict) -> int:
    """Replace a missing c. with the ClinVar name, or for ClinVar variants
    named only genomically, the c.-N / c.*N computed from the MANE transcript;
    returns the number filled."""
    wanted = {vid: _variation_ids(v) for vid, v in (variants or {}).items()
              if isinstance(v, dict) and not v.get("specialized") and _missing(v.get("HGVS_C"))
              and any(i not in _MISSING for i in _variation_ids(v))}
    if not wanted:
        return 0
    names = lookup(i for ids in wanted.values() for i in ids)
    unnamed = [vid for vid, ids in wanted.items() if not any(i in names for i in ids)]
    mane = mane_transcripts(
        str(o.get("ensembl_transcript") or o.get("transcript") or "")
        for vid in unnamed for o in [variants[vid]] + list(variants[vid].get("transcript_options") or []))
    filled = 0
    for vid, ids in wanted.items():
        v = variants[vid]
        name = next((names[i] for i in ids if i in names), None)
        source = "clinvar"
        if not name:
            name, source = _computed_name(v, mane), "mane"
        if not name:
            continue
        transcript, gene, hgvs_c = name
        hgvs_p = str(v.get("HGVS_P") or "").strip()
        hgvs_p = "" if _missing(hgvs_p) else hgvs_p.split(":", 1)[-1]
        # The c. is relative to ClinVar's transcript, so its gene is shown.
        _apply(v, transcript, gene, hgvs_c, hgvs_p, source)
        for option in v.get("transcript_options") or []:
            if option.get("key") == v.get("selected_transcript_key") or (
                    _missing(option.get("HGVS_C")) and option.get("gene_symbol") == gene):
                _apply(option, transcript, gene, hgvs_c, "", source)
        filled += 1
    return filled
