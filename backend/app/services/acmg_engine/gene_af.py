"""Population frequency of each gene's known pathogenic variants (gene-specific BS1 / PM2).

BS1 asks whether a variant is "more common than expected for the disorder".
How common a disease allele can be differs a lot between genes: G6PD
deficiency is common in East Asia and its pathogenic variants reach about 1 %
there, while severe dominant disorders have none above 0.01 %.  This module
records, for every ClinVar P/LP variant, its gnomAD frequency on the same
scale the engine uses for ``max_af`` (gnomAD genome overall AF, and overall /
East Asian AF of the dbNSFP exome and joint columns); the engine then derives a gene
threshold from the k-th most common of them (rulebook
``frequency.gene_threshold``).

``gene_af.sqlite`` (next to ``acmg_refs.sqlite``) has one table::

    plp_af(gene, variant_key, stars, af, af_global, af_eas, af_grpmax, grpmax, name)

``af`` is the engine-scale value (0 when gnomAD has no allele); ``af_eas``
(including the genome East Asian AF), ``af_grpmax`` / ``grpmax`` are kept for
the report only.  Indels are looked up in the genome VCFs only (dbNSFP has
SNVs), so their exome frequency is missing.  Building queries the gnomAD genome VCFs with ``bcftools`` and
dbNSFP with ``tabix`` (both region lookups on indexed files).
"""
from __future__ import annotations

import csv
import gzip
import json
import os
import shutil
import sqlite3
import subprocess
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from . import parse as P
from .ref_store import _NAME_RE, classify_clinvar, file_signature, review_stars

SCHEMA_VERSION = 1
GENE_AF_DB_NAME = "gene_af.sqlite"
CHROMS = [str(i) for i in range(1, 23)] + ["X", "Y"]
# dbNSFP columns read when present: overall + East Asian AF of the blocks the pipeline
# copies into GNOMAD_E_*_DBNSFP / GNOMAD41_JOINT_* (exomes in 4.9c, joint in 5.3a)
DBNSFP_BLOCKS = ("gnomAD4.1_joint", "gnomAD_exomes")


def _number(value) -> float | None:
    try:
        out = float(value)
    except (TypeError, ValueError):
        return None
    return out if out == out else None


def _max(values) -> float | None:
    nums = [v for v in values if v is not None]
    return max(nums) if nums else None


# ── ClinVar ────────────────────────────────────────────────────────────────
def iter_plp(variant_summary: Path, min_stars: int = 1, genes: set | None = None,
             categories=("P", "LP")):
    """GRCh38 germline ClinVar P/LP (non-conflicting) records with a VCF allele and one gene.

    ``categories`` widens it to other ClinVar classes (``P.clinvar_category``:
    P / LP / VUS / LB / B); each record carries its ``category``.

    ``csv.reader`` with column indexes and the cheap assembly / gene checks first:
    the file has about 8 million rows (both assemblies), most of them skipped."""
    opener = gzip.open if str(variant_summary).endswith((".gz", ".bgz")) else open
    with opener(variant_summary, "rt", encoding="utf-8", errors="replace", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = [h.lstrip("#") for h in next(reader, [])]
        col = {name: i for i, name in enumerate(header)}

        def idx(name):
            return col.get(name, -1)

        i_asm, i_sig, i_rev = idx("Assembly"), idx("ClinicalSignificance"), idx("ReviewStatus")
        i_origin, i_chrom, i_pos = idx("OriginSimple"), idx("Chromosome"), idx("PositionVCF")
        i_ref, i_alt, i_name, i_gene = (idx("ReferenceAlleleVCF"), idx("AlternateAlleleVCF"),
                                        idx("Name"), idx("GeneSymbol"))
        width = max(col.values()) + 1 if col else 0
        for fields in reader:
            if len(fields) < width or fields[i_asm] != "GRCh38":
                continue
            name_text = fields[i_name].strip() if i_name >= 0 else ""
            gene = fields[i_gene].strip() if i_gene >= 0 else ""
            if genes and gene not in genes and not any(f"({g})" in name_text for g in genes):
                continue
            category = P.clinvar_category(fields[i_sig])
            if category not in categories:
                continue
            stars = review_stars(fields[i_rev] if i_rev >= 0 else "")
            if stars < min_stars:
                continue
            origin = (fields[i_origin] if i_origin >= 0 else "").lower()
            if origin and "germline" not in origin:
                continue
            chrom = fields[i_chrom].strip()
            pos = fields[i_pos].strip() if i_pos >= 0 else ""
            ref = fields[i_ref].strip().upper() if i_ref >= 0 else ""
            alt = fields[i_alt].strip().upper() if i_alt >= 0 else ""
            if chrom not in CHROMS or not pos.isdigit() or not ref or not alt or ref == alt:
                continue
            if not set(ref + alt) <= set("ACGT"):
                continue
            name_m = _NAME_RE.match(name_text)
            if not gene or ";" in gene or gene == "-":
                gene = name_m.group("gene").strip() if name_m else ""
            if not gene or (genes and gene not in genes):
                continue
            name = ""
            if name_m:
                name = name_m.group("c") + (f" ({name_m.group('p')})" if name_m.group("p") else "")
            yield {"gene": gene, "variant_key": f"chr{chrom}-{pos}-{ref}-{alt}", "stars": stars,
                   "chrom": chrom, "pos": int(pos), "ref": ref, "alt": alt, "name": name,
                   "category": category}


def collect_plp(variant_summary: Path, min_stars: int = 1, genes: set | None = None) -> dict[str, dict]:
    """variant_key -> record (highest star rating kept for duplicate rows)."""
    out: dict[str, dict] = {}
    for rec in iter_plp(variant_summary, min_stars, genes):
        old = out.get(rec["variant_key"])
        if old is None or rec["stars"] > old["stars"]:
            out[rec["variant_key"]] = rec
    return out


# ── gnomAD genomes (bcftools) ──────────────────────────────────────────────
def gnomad_genome_path(gnomad_dir: Path, chrom: str) -> Path:
    return Path(gnomad_dir) / f"gnomad.genomes.v4.1.sites.chr{chrom}.vcf.bgz"


def _regions_file(directory: Path, name: str, chrom_label: str, positions) -> Path:
    path = Path(directory) / name
    with open(path, "w", encoding="utf-8") as handle:
        for pos in sorted(set(positions)):
            handle.write(f"{chrom_label}\t{pos}\t{pos}\n")
    return path


def query_gnomad_genome(vcf: Path, records: list[dict], workdir: Path, bcftools: str = "bcftools") -> dict:
    """variant_key -> {af, af_eas, af_grpmax, grpmax} from one per-chromosome gnomAD genome VCF."""
    if not records:
        return {}
    chrom = records[0]["chrom"]
    regions = _regions_file(workdir, f"genome_{chrom}.regions", f"chr{chrom}", (r["pos"] for r in records))
    fmt = "%CHROM\t%POS\t%REF\t%ALT\t%INFO/AF\t%INFO/AF_eas\t%INFO/AF_grpmax\t%INFO/grpmax\n"
    proc = subprocess.run([bcftools, "query", "-R", str(regions), "-f", fmt, str(vcf)],
                          capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        raise RuntimeError(f"bcftools query {vcf} failed: {proc.stderr.strip()[:500]}")
    wanted = {r["variant_key"] for r in records}
    out: dict[str, dict] = {}
    for line in proc.stdout.splitlines():
        fields = line.split("\t")
        if len(fields) < 8:
            continue
        c, pos, ref, alt = fields[:4]
        c = c[3:] if c.startswith("chr") else c
        key = f"chr{c}-{pos}-{ref.upper()}-{alt.upper()}"
        if key not in wanted:
            continue
        out[key] = {"af": _number(fields[4]), "af_eas": _number(fields[5]),
                    "af_grpmax": _number(fields[6]), "grpmax": "" if fields[7] == "." else fields[7]}
    return out


# ── dbNSFP (tabix) ─────────────────────────────────────────────────────────
def dbnsfp_columns(header: list[str]) -> dict[str, int]:
    """Column index of the overall / East Asian / popmax AF for each gnomAD block present."""
    index = {name: i for i, name in enumerate(header)}
    out: dict[str, int] = {}
    for block in DBNSFP_BLOCKS:
        for suffix, label in (("AF", "af"), ("EAS_AF", "af_eas"), ("POPMAX_AF", "af_grpmax")):
            name = f"{block}_{suffix}"
            if name in index:
                out[f"{block}:{label}"] = index[name]
    return out


def _dbnsfp_header(path: Path) -> list[str]:
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        return handle.readline().rstrip("\n").lstrip("#").split("\t")


def _tabix_sequences(path: Path, tabix: str) -> set[str]:
    proc = subprocess.run([tabix, "-l", str(path)], capture_output=True, text=True, check=False)
    return set(proc.stdout.split()) if proc.returncode == 0 else set()


def query_dbnsfp(path: Path, records: list[dict], workdir: Path, tabix: str = "tabix") -> dict:
    """variant_key -> {"<block>:af": x, ...} for SNVs (dbNSFP has single-nucleotide variants only)."""
    snvs = [r for r in records if len(r["ref"]) == 1 and len(r["alt"]) == 1]
    if not snvs:
        return {}
    header = _dbnsfp_header(path)
    cols = dbnsfp_columns(header)
    if not cols:
        return {}
    try:
        i_chr, i_pos = header.index("chr"), header.index("pos(1-based)")
        i_ref, i_alt = header.index("ref"), header.index("alt")
    except ValueError:
        i_chr, i_pos, i_ref, i_alt = 0, 1, 2, 3
    seqs = _tabix_sequences(path, tabix)
    chrom = snvs[0]["chrom"]
    label = chrom if (chrom in seqs or not seqs) else f"chr{chrom}"
    regions = _regions_file(workdir, f"dbnsfp_{Path(path).name}_{chrom}.regions", label,
                            (r["pos"] for r in snvs))
    proc = subprocess.run([tabix, "-R", str(regions), str(path)], capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        raise RuntimeError(f"tabix {path} failed: {proc.stderr.strip()[:500]}")
    wanted = {r["variant_key"] for r in snvs}
    out: dict[str, dict] = {}
    for line in proc.stdout.splitlines():
        fields = line.split("\t")
        if len(fields) <= max(cols.values()):
            continue
        c = fields[i_chr]
        c = c[3:] if c.startswith("chr") else c
        key = f"chr{c}-{fields[i_pos]}-{fields[i_ref].upper()}-{fields[i_alt].upper()}"
        if key not in wanted:
            continue
        values = {name: _number(fields[i]) for name, i in cols.items()}
        prior = out.get(key) or {}
        out[key] = {name: _max((prior.get(name), v)) for name, v in values.items()}
    return out


# ── combine / build ────────────────────────────────────────────────────────
def combine(genome: dict | None, dbnsfp: list[dict]) -> dict:
    """Engine-scale AF (0 when absent): the rulebook's ``large_sources`` use the genome
    overall AF but not the genome East Asian AF (small sample, display only), and the
    overall / East Asian AF of the exome and joint data."""
    overall, eas, grpmax = [], [], []
    grpmax_pop = ""
    genome_eas = None
    if genome:
        overall.append(genome.get("af"))
        genome_eas = genome.get("af_eas")
        grpmax.append(genome.get("af_grpmax"))
        grpmax_pop = genome.get("grpmax") or ""
    for values in dbnsfp:
        for name, value in (values or {}).items():
            kind = name.split(":", 1)[1]
            {"af": overall, "af_eas": eas, "af_grpmax": grpmax}[kind].append(value)
    af_global, af_eas = _max(overall), _max(eas)
    # engine's frequency.fallback_sources: gnomAD 2.1.1 exomes only when gnomAD 4.1 has no value
    v4 = [genome.get("af")] if genome else []
    for values in dbnsfp:
        v4 += [v for name, v in (values or {}).items()
               if name.split(":", 1)[0] != "gnomAD_exomes" and name.split(":", 1)[1] in ("af", "af_eas")]
    af = _max((af_global, af_eas)) or 0.0

    def by_pop(kind):
        # population by population: 2.1.1 only without a 4.1 value of the same population
        new = [genome.get("af")] if genome and kind == "af" else []
        old = []
        for values in dbnsfp:
            for name, v in (values or {}).items():
                source, k = name.split(":", 1)
                if k == kind:
                    (old if source == "gnomAD_exomes" else new).append(v)
        return _max(new) if _max(new) is not None else _max(old)
    af_pop = _max((by_pop("af"), by_pop("af_eas"))) or 0.0
    return {"af": af, "af_v4": _max(v4) if _max(v4) is not None else af, "af_v4_pop": af_pop,
            "af_global": af_global,
            "af_eas": _max((af_eas, genome_eas)), "af_grpmax": _max(grpmax), "grpmax": grpmax_pop}


def lookup_af(records: dict[str, dict], *, gnomad_dir: Path, dbnsfp: list[Path], workdir_parent: Path,
              threads: int = 4, bcftools: str = "bcftools", tabix: str = "tabix", progress=None):
    """gnomAD genome and dbNSFP values for ``records`` (variant_key -> record), one
    chromosome per thread.  Returns ``(genome, extra)``: variant_key -> genome values,
    variant_key -> [dbNSFP values per file]; feed both to :func:`combine`."""
    say = progress or (lambda msg: None)
    dbnsfp = [Path(p) for p in (dbnsfp or []) if p]
    by_chrom: dict[str, list[dict]] = {}
    for rec in records.values():
        by_chrom.setdefault(rec["chrom"], []).append(rec)
    genome: dict[str, dict] = {}
    extra: dict[str, list[dict]] = {}
    work = Path(tempfile.mkdtemp(prefix="gene_af_", dir=workdir_parent))
    try:
        def one(chrom: str):
            recs = by_chrom[chrom]
            started = time.time()
            g = {}
            vcf = gnomad_genome_path(gnomad_dir, chrom)
            if vcf.is_file():
                g = query_gnomad_genome(vcf, recs, work, bcftools)
            say(f"chr{chrom}：{len(recs)} 個變異，gnomAD genome 找到 {len(g)}（{time.time() - started:.0f} 秒）")
            d = []
            for p in dbnsfp:
                part = query_dbnsfp(p, recs, work, tabix)
                d.append(part)
                say(f"chr{chrom}：dbNSFP {Path(p).name} 找到 {len(part)}（{time.time() - started:.0f} 秒）")
            return g, d
        with ThreadPoolExecutor(max_workers=max(1, threads)) as pool:
            for g, d in pool.map(one, sorted(by_chrom, key=lambda c: -len(by_chrom[c]))):
                genome.update(g)
                for i, part in enumerate(d):
                    for key, values in part.items():
                        extra.setdefault(key, [{} for _ in dbnsfp])[i] = values
    finally:
        shutil.rmtree(work, ignore_errors=True)
    return genome, extra


def build_gene_af_db(out_dir: Path, *, clinvar_summary: Path, gnomad_dir: Path, dbnsfp: list[Path] | None = None,
                     clinvar_release: str = "", threads: int = 4, bcftools: str = "bcftools",
                     tabix: str = "tabix", genes: set[str] | None = None, progress=None) -> dict:
    """Build ``gene_af.sqlite`` in ``out_dir`` atomically; returns counts."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    final = out_dir / GENE_AF_DB_NAME
    tmp = out_dir / f".{GENE_AF_DB_NAME}.{os.getpid()}.tmp"
    if tmp.exists():
        tmp.unlink()
    dbnsfp = [Path(p) for p in (dbnsfp or []) if p]
    say = progress or (lambda msg: None)
    started = time.time()
    say(f"讀取 ClinVar variant_summary（約 800 萬列，需數分鐘）：{clinvar_summary}")
    records = collect_plp(clinvar_summary, genes=set(genes) if genes else None)
    say(f"ClinVar P/LP ≥1★：{len(records)} 個變異（{time.time() - started:.0f} 秒）")
    genome, extra = lookup_af(records, gnomad_dir=gnomad_dir, dbnsfp=dbnsfp, workdir_parent=out_dir,
                              threads=threads, bcftools=bcftools, tabix=tabix, progress=say)
    rows = []
    counts = {"variants": len(records), "in_gnomad_genome": 0, "in_dbnsfp": 0, "af_gt_0": 0}
    for key, rec in records.items():
        g = genome.get(key)
        d = extra.get(key) or []
        counts["in_gnomad_genome"] += g is not None
        counts["in_dbnsfp"] += any(d)
        af = combine(g, d)
        counts["af_gt_0"] += af["af"] > 0
        rows.append((rec["gene"], key, rec["stars"], af["af"], af["af_global"], af["af_eas"],
                     af["af_grpmax"], af["grpmax"], rec["name"]))
    conn = sqlite3.connect(tmp)
    try:
        conn.executescript(
            """
            PRAGMA journal_mode=OFF; PRAGMA synchronous=OFF;
            CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT NOT NULL);
            CREATE TABLE plp_af (gene TEXT NOT NULL, variant_key TEXT NOT NULL, stars INTEGER NOT NULL,
                                 af REAL NOT NULL, af_global REAL, af_eas REAL, af_grpmax REAL,
                                 grpmax TEXT, name TEXT, PRIMARY KEY (gene, variant_key)) WITHOUT ROWID;
            """
        )
        conn.executemany("INSERT OR REPLACE INTO plp_af VALUES (?,?,?,?,?,?,?,?,?)", rows)
        counts["genes"] = conn.execute("SELECT COUNT(DISTINCT gene) FROM plp_af").fetchone()[0]
        meta = {
            "schema_version": str(SCHEMA_VERSION),
            "built_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
            "clinvar_release": clinvar_release,
            "sources": json.dumps({
                "clinvar_summary": file_signature(clinvar_summary),
                "gnomad_dir": str(gnomad_dir),
                "dbnsfp": [file_signature(p) for p in dbnsfp],
            }, ensure_ascii=False),
            "counts": json.dumps(counts),
        }
        conn.executemany("INSERT INTO meta VALUES (?,?)", sorted(meta.items()))
        conn.commit()
        check = conn.execute("PRAGMA quick_check").fetchone()[0]
        if check != "ok":
            raise RuntimeError(f"gene_af quick_check failed: {check}")
    finally:
        conn.close()
    os.replace(tmp, final)
    return counts


def name_kind(name: str) -> str:
    """Class of a stored ClinVar name ("c.… (p.…)"): "lof" (stop-gain, frameshift,
    canonical splice), "coding" (other protein change: missense, in-frame, stop-lost)
    or "noncoding" (synonymous, intronic, UTR)."""
    hgvs_c, _, rest = (name or "").partition(" (")
    hgvs_p = rest.rstrip(")").strip() if rest else ""
    try:
        kind = classify_clinvar({"hgvs_c": hgvs_c.strip(), "hgvs_p": hgvs_p})[0]
    except Exception:  # noqa: BLE001 - unparsable name
        kind = "other"
    if kind in ("truncating", "splice"):
        return "lof"
    if kind == "missense":
        return "coding"
    if hgvs_p.startswith("p.") and "=" not in hgvs_p and "?" not in hgvs_p:
        return "coding"
    return "noncoding"


def name_is_lof(name: str) -> bool:
    """Stop-gain, frameshift or canonical splice from the stored ClinVar name."""
    return name_kind(name) == "lof"


class GeneAfTable:
    """Read side: gene -> P/LP variants sorted by AF (highest first)."""

    def __init__(self, path: Path):
        self.path = Path(path)
        self._conn = sqlite3.connect(f"file:{self.path}?mode=ro&immutable=1", uri=True, check_same_thread=False)
        self._cache: dict[str, list[dict]] = {}

    def signature(self) -> dict:
        info = file_signature(self.path)
        hit = self._conn.execute("SELECT value FROM meta WHERE key='clinvar_release'").fetchone()
        if hit:
            info["clinvar_release"] = hit[0]
        return info

    def gene(self, gene: str) -> list[dict]:
        if gene not in self._cache:
            rows = self._conn.execute(
                "SELECT variant_key, stars, af, af_grpmax, grpmax, name FROM plp_af WHERE gene=? "
                "ORDER BY af DESC, variant_key", (gene,)).fetchall()
            self._cache[gene] = [{"variant_key": k, "stars": int(s), "af": float(a), "af_grpmax": g,
                                  "grpmax": gp or "", "name": n or "", "kind": name_kind(n or ""),
                                  "lof": name_kind(n or "") == "lof"}
                                 for k, s, a, g, gp, n in rows]
        return self._cache[gene]

    def close(self) -> None:
        self._conn.close()
