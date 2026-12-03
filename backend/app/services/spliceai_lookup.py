"""Direct lookup of Illumina's precomputed SpliceAI scores (no VEP plugin).

The VEP SpliceAI plugin only returns a score when the gene symbol in the
SpliceAI file matches VEP's symbol.  The precomputed files use 2019 symbols
(e.g. ``HIST1H4E``) while VEP 115 uses current HGNC symbols (``H4C5``), so
every renamed gene silently lost its scores.  This module reads the files
with ``tabix -R`` and matches genes through the HGNC previous-symbol table.

Score per site = max |DS_AG|, |DS_AL|, |DS_DG|, |DS_DL| of the entries whose
gene matches one of the variant's genes (current or previous HGNC symbol);
when none matches (or no gene is given) the maximum over all entries.
"""
from __future__ import annotations

import os
import shutil
import subprocess
import tempfile
from pathlib import Path

Key = tuple[str, str, str, str]          # (chrom as in the TSV, pos, ref, alt)


def default_paths() -> tuple[Path, Path]:
    try:
        from .. import config
        base = Path(config.BIOTOOLS_DIR) / "spliceai"
    except Exception:  # noqa: BLE001 — scripts without the app config
        base = Path(os.environ.get("NGS_UI_HOME") or Path.home() / "NGS_UI") / "biotools" / "spliceai"
    return (base / "spliceai_scores.raw.snv.hg38.vcf.gz",
            base / "spliceai_scores.raw.indel.hg38.vcf.gz")


def tabix_binary() -> str | None:
    return shutil.which(os.environ.get("TABIX_BIN") or "tabix")


def available(snv: Path | None = None, indel: Path | None = None) -> bool:
    d_snv, d_indel = default_paths()
    files = [Path(snv or d_snv), Path(indel or d_indel)]
    return bool(tabix_binary()) and all(p.is_file() and Path(f"{p}.tbi").is_file() for p in files)


def _bare(chrom: str) -> str:
    value = str(chrom or "").strip()
    return value[3:] if value.lower().startswith("chr") else value


def parse_info(info: str) -> list[tuple[str, str, float]]:
    """``[(allele, symbol, max |DS|)]`` from a VCF INFO field with ``SpliceAI=``."""
    out = []
    for field in info.split(";"):
        if not field.startswith("SpliceAI="):
            continue
        for entry in field[len("SpliceAI="):].split(","):
            parts = entry.split("|")
            if len(parts) < 6:
                continue
            scores = []
            for token in parts[2:6]:
                try:
                    scores.append(abs(float(token)))
                except ValueError:
                    pass
            if scores:
                out.append((parts[0], parts[1], max(scores)))
    return out


def _canonical(symbol: str) -> str:
    try:
        from .panel_deadzone import canonical_panel_gene_symbol
        return (canonical_panel_gene_symbol(symbol) or symbol).upper()
    except Exception:  # noqa: BLE001 — alias table missing: compare as written
        return (symbol or "").upper()


def choose(entries: list[tuple[str, float]], genes) -> float | None:
    """Score from ``[(symbol, score)]``: entries of the variant's genes first, else all."""
    if not entries:
        return None
    wanted = {str(g).strip().upper() for g in genes or () if str(g or "").strip()}
    wanted |= {_canonical(g) for g in wanted}
    matched = [score for symbol, score in entries
               if symbol.upper() in wanted or _canonical(symbol) in wanted]
    return max(matched or [score for _symbol, score in entries])


def _query(path: Path, keys: list[Key], tabix: str, workdir: Path) -> dict[Key, list[tuple[str, float]]]:
    listed = subprocess.run([tabix, "-l", str(path)], check=True, capture_output=True, text=True).stdout.split()
    prefixed = any(name.lower().startswith("chr") for name in listed)
    wanted: dict[tuple[str, str, str, str], list[Key]] = {}
    regions = set()
    for key in keys:
        chrom, pos, ref, alt = key
        file_chrom = ("chr" + _bare(chrom)) if prefixed else _bare(chrom)
        if file_chrom not in listed:
            continue
        wanted.setdefault((file_chrom, str(pos), ref, alt), []).append(key)
        regions.add((file_chrom, int(pos)))
    found: dict[Key, list[tuple[str, float]]] = {}
    if not regions:
        return found
    order = {name: i for i, name in enumerate(listed)}
    regions_file = workdir / f"{path.name}.regions"
    with regions_file.open("w", encoding="utf-8") as handle:
        for chrom, pos in sorted(regions, key=lambda r: (order.get(r[0], 1 << 30), r[1])):
            handle.write(f"{chrom}\t{pos}\t{pos}\n")
    proc = subprocess.Popen([tabix, "-R", str(regions_file), str(path)],
                            stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    assert proc.stdout is not None
    for line in proc.stdout:
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 8:
            continue
        for alt in cols[4].split(","):
            targets = wanted.get((cols[0], cols[1], cols[3], alt))
            if not targets:
                continue
            entries = [(symbol, score) for allele, symbol, score in parse_info(cols[7]) if allele == alt]
            for key in targets:
                found.setdefault(key, []).extend(entries)
    _out, err = proc.communicate()
    if proc.returncode != 0:
        raise subprocess.CalledProcessError(proc.returncode, proc.args, stderr=err)
    return found


def lookup(sites: dict[Key, set], *, snv: Path | None = None, indel: Path | None = None,
           tabix: str | None = None, workdir: Path | None = None) -> dict[Key, float]:
    """Score per site; sites missing from the files are left out.

    ``sites`` maps ``(chrom, pos, ref, alt)`` (chrom with or without ``chr``)
    to the gene symbols of the variant's rows.  SNVs (single base REF and ALT)
    are looked up in the SNV file, everything else in the indel file.
    """
    if not sites:
        return {}
    d_snv, d_indel = default_paths()
    snv, indel = Path(snv or d_snv), Path(indel or d_indel)
    tabix = tabix or tabix_binary()
    if not tabix:
        raise FileNotFoundError("tabix not found")
    groups: dict[Path, list[Key]] = {snv: [], indel: []}
    for key in sites:
        _chrom, _pos, ref, alt = key
        if not ref or not alt or "*" in (ref, alt):
            continue
        groups[snv if len(ref) == 1 and len(alt) == 1 else indel].append(key)
    entries: dict[Key, list[tuple[str, float]]] = {}
    with tempfile.TemporaryDirectory(prefix="spliceai-lookup-", dir=workdir) as tmp:
        for path, keys in groups.items():
            if keys:
                entries.update(_query(path, keys, tabix, Path(tmp)))
    out = {}
    for key, found in entries.items():
        score = choose(found, sites.get(key) or ())
        if score is not None:
            out[key] = score
    return out
