"""Copy-number coverage tracks for the IGV modal.

Large CNV/SV events used to be shown by loading every read in a window
of up to 5 Mb, which on WGS made Chrome run out of memory. The pipelines
already write per-bin coverage signals, so the IGV modal shows those for
the whole event and only loads reads when the reviewer zooms in.

Everything is found next to the sample's BAM; nothing new is computed in
the pipeline:

* DRAGEN ``<run>/bam/<ID>.bam`` →
  ``<run>/other/<ID>/germline_seq/<ID>.tn.bw`` (bigWig: igv.js reads it
  directly with HTTP range requests; log2) and ``<ID>.seg.called`` (segments; ``Segment_Mean`` is a linear
  ratio, 1 = normal, so it is converted to log2 here — ``seg.bw`` holds
  the same linear values and would sit 1 unit too high on a log2 axis).
* NCKUH ``<batch>/<ID>/02_alignment/*.bam`` → ``<batch>/<ID>/05_cnv_sv/``
  ``<ID>.denoisedCR.tsv`` (GATK, WES), ``<ID>.aligned.sorted.cnr`` /
  ``.cns`` (CNVkit, WGS) and ``03_alignment_qc/<ID>.regions.bed.gz``
  (mosdepth raw depth per target, WES). These are plain text, so
  :func:`chromosome_data` parses a file once (cached by size and mtime)
  and returns one chromosome at a time.

B-allele frequency comes from the sample's small-variant VCF for both
pipelines (DRAGEN ``<run>/vcf.gz/<ID>.hard-filtered.vcf.gz``, NCKUH
``04_snv_indel/<ID>.ensemble.fixed.vcf.gz``), see :func:`baf_data`.

All values except mosdepth depth and BAF are log2 copy ratios with 0 = normal.
GATK's denoised copy ratio is linear and its scale depends on the panel,
so it is divided by the sample's autosomal median before taking log2;
DRAGEN Segment_Mean is already relative to normal (1) and only log2'd.
"""
from __future__ import annotations

import bisect
import gzip
import math
import os
import shutil
import subprocess
import threading
from array import array
from collections import OrderedDict
from pathlib import Path

# kind → (role, label). role: "signal" = per-bin points, "segment" =
# segmentation line drawn over the signal, "baf" = B-allele frequency,
# "depth" = raw mean depth (optional, off by default).
KINDS = {
    "dragen_tn":   ("signal",  "DRAGEN tangent-normalized coverage (log2)"),
    "dragen_seg":  ("segment", "DRAGEN segments (log2)"),  # from .seg.called
    "vcf_baf":     ("baf",     "B-allele frequency (SNV VCF)"),
    "gatk_cr":     ("signal",  "GATK denoised copy ratio (log2, 相對個案中位數)"),
    "cnvkit_cnr":  ("signal",  "CNVkit bins (log2)"),
    "cnvkit_cns":  ("segment", "CNVkit segments (log2)"),
    "mosdepth":    ("depth",   "mosdepth mean depth per target"),
}

# Text formats handled by chromosome_data(); identified by file name so
# the API never trusts a client-supplied format.
_TEXT_SUFFIXES = (
    (".seg.called", "dragen_seg"),
    (".denoisedCR.tsv", "gatk_cr"),
    (".cnr", "cnvkit_cnr"),
    (".cns", "cnvkit_cns"),
    (".regions.bed.gz", "mosdepth"),
)

# Refuse to parse anything larger: WGS CNVkit .cnr is ~30 MB, WES GATK
# and mosdepth files a few MB. A WGS mosdepth run by small windows would
# be far larger and is not offered.
MAX_TEXT_BYTES = 200 * 1024 * 1024
MAX_FEATURES = 60000
LOG2_FLOOR = -5.0

_CACHE_SIZE = 4
_cache: "OrderedDict[tuple, dict]" = OrderedDict()
_cache_lock = threading.Lock()


def text_kind(path: Path) -> str:
    name = path.name
    for suffix, kind in _TEXT_SUFFIXES:
        if name.endswith(suffix):
            return kind
    return ""


def _first_file(folder: Path, names: list[str], pattern: str = "") -> Path | None:
    for name in names:
        p = folder / name
        if p.is_file():
            return p
    if pattern and folder.is_dir():
        hits = sorted(p for p in folder.glob(pattern) if p.is_file())
        if len(hits) == 1:
            return hits[0]
    return None


def _entry(kind: str, path: Path, *, fmt: str) -> dict:
    role, label = KINDS[kind]
    return {"kind": kind, "role": role, "label": label, "format": fmt, "path": str(path)}


def _dragen_tracks(bam: Path) -> list[dict]:
    sid = bam.name[:-len(".bam")] if bam.name.endswith(".bam") else bam.stem
    folder = bam.parent.parent / "other" / sid / "germline_seq"
    out = []
    p = folder / f"{sid}.tn.bw"
    if p.is_file():
        out.append(_entry("dragen_tn", p, fmt="bigwig"))
    p = folder / f"{sid}.seg.called"
    if p.is_file():
        out.append(_entry("dragen_seg", p, fmt="data"))
    # BAF from the small-variant VCF (same calculation as NCKUH), not
    # DRAGEN's baf.bw: its zoomed-out means blur a deletion's 0/1 bands.
    p = _indexed_vcf(bam.parent.parent / "vcf.gz" / f"{sid}.hard-filtered.vcf.gz")
    if p:
        out.append(_entry("vcf_baf", p, fmt="baf"))
    return out


def _indexed_vcf(path: Path) -> Path | None:
    if not path.is_file():
        return None
    for suffix in (".tbi", ".csi"):
        if Path(str(path) + suffix).is_file():
            return path
    return None


def _nckuh_tracks(bam: Path) -> list[dict]:
    sample_dir = bam.parent.parent
    sid = sample_dir.name
    cnv = sample_dir / "05_cnv_sv"
    qc = sample_dir / "03_alignment_qc"
    out = []
    p = _first_file(cnv, [f"{sid}.denoisedCR.tsv"], "*.denoisedCR.tsv")
    if p:
        out.append(_entry("gatk_cr", p, fmt="data"))
    p = _first_file(cnv, [f"{sid}.aligned.sorted.cnr", f"{sid}.cnr"], "*.cnr")
    if p:
        out.append(_entry("cnvkit_cnr", p, fmt="data"))
    # The plain segmentation (.cns), not the *.call.cns files: the two
    # call files disagree on copy number, so only log2 is drawn.
    p = _first_file(cnv, [f"{sid}.aligned.sorted.cns", f"{sid}.cns"])
    if p:
        out.append(_entry("cnvkit_cns", p, fmt="data"))
    p = _first_file(qc, [f"{sid}.regions.bed.gz"])
    if p:
        try:
            small = p.stat().st_size <= 50 * 1024 * 1024
        except OSError:
            small = False
        if small:
            out.append(_entry("mosdepth", p, fmt="data"))
    snv = sample_dir / "04_snv_indel"
    p = _first_file(snv, [f"{sid}.ensemble.fixed.vcf.gz"], "*.ensemble.fixed.vcf.gz")
    p = _indexed_vcf(p) if p else None
    if p:
        out.append(_entry("vcf_baf", p, fmt="baf"))
    return out


def tracks_for_bam(bam: Path) -> list[dict]:
    """Coverage files available for the sample that owns ``bam``."""
    if bam.parent.name == "bam":
        return _dragen_tracks(bam)
    if bam.parent.name == "02_alignment":
        return _nckuh_tracks(bam)
    return []


def _chrom_key(chrom: str) -> str:
    c = str(chrom or "").strip()
    if c.lower().startswith("chr"):
        c = c[3:]
    c = c.upper()
    return "M" if c == "MT" else c


def _is_autosome(key: str) -> bool:
    return key.isdigit() and 1 <= int(key) <= 22


def _open_text(path: Path):
    if path.name.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def _parse(path: Path, kind: str) -> dict:
    """Return {chrom_key: (chrom_name, starts, ends, values)} sorted by start."""
    rows: dict[str, tuple[str, array, array, array]] = {}
    value_col = None
    chrom_col, start_col, end_col = 0, 1, 2
    with _open_text(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("@") or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if kind != "mosdepth" and value_col is None:
                header = [h.strip() for h in parts]
                if kind == "dragen_seg":
                    want, alt = "Segment_Mean", None
                    try:
                        chrom_col = header.index("Chromosome")
                        start_col = header.index("Start")
                        end_col = header.index("End")
                    except ValueError:
                        raise ValueError(f"{path.name}: 找不到 Chromosome／Start／End 欄")
                elif kind == "gatk_cr":
                    want, alt = "LINEAR_COPY_RATIO", "LOG2_COPY_RATIO"
                else:
                    want, alt = "log2", None
                if want in header:
                    value_col = header.index(want)
                    continue
                if alt and alt in header:
                    value_col = header.index(alt)
                    kind = "gatk_log2"
                    continue
                raise ValueError(f"{path.name}: 找不到 {want} 欄")
            if len(parts) < 4:
                continue
            col = len(parts) - 1 if kind == "mosdepth" else value_col
            try:
                start = int(parts[start_col])
                end = int(parts[end_col])
                value = float(parts[col])
            except (ValueError, IndexError):
                continue
            if not math.isfinite(value):
                continue
            # GATK intervals are 1-based closed; BED-like files 0-based.
            if kind in ("gatk_cr", "gatk_log2"):
                start -= 1
            if kind == "dragen_seg":
                # Linear ratio (1 = normal) → log2; 0 or ~0 copies floor.
                value = max(LOG2_FLOOR, math.log2(value)) if value > 0 else LOG2_FLOOR
            key = _chrom_key(parts[chrom_col])
            if key not in rows:
                rows[key] = (parts[chrom_col], array("q"), array("q"), array("d"))
            _, s, e, v = rows[key]
            s.append(start)
            e.append(end)
            v.append(value)
    if kind == "gatk_cr":
        auto = sorted(x for key, (_, _, _, v) in rows.items() if _is_autosome(key) for x in v if x > 0)
        median = auto[len(auto) // 2] if auto else 0.0
        if median <= 0:
            raise ValueError(f"{path.name}: 無法計算中位數")
        for key, (_, _, _, v) in rows.items():
            for i, x in enumerate(v):
                v[i] = math.log2(x / median) if x > 0 else LOG2_FLOOR
                if v[i] < LOG2_FLOOR:
                    v[i] = LOG2_FLOOR
    out = {}
    for key, (name, s, e, v) in rows.items():
        order = sorted(range(len(s)), key=s.__getitem__)
        if any(order[i] != i for i in range(len(order))):
            s = array("q", (s[i] for i in order))
            e = array("q", (e[i] for i in order))
            v = array("d", (v[i] for i in order))
        out[key] = (name, s, e, v)
    return out


def _parsed(path: Path, kind: str) -> dict:
    st = path.stat()
    if st.st_size > MAX_TEXT_BYTES:
        raise ValueError(f"{path.name} 太大（{st.st_size // (1024 * 1024)} MB）")
    key = (str(path), st.st_size, st.st_mtime_ns)
    with _cache_lock:
        hit = _cache.get(key)
        if hit is not None:
            _cache.move_to_end(key)
            return hit
    data = _parse(path, kind)
    with _cache_lock:
        _cache[key] = data
        _cache.move_to_end(key)
        while len(_cache) > _CACHE_SIZE:
            _cache.popitem(last=False)
    return data


def _downsample(s, e, v, limit: int):
    n = len(s)
    if n <= limit:
        return list(s), list(e), list(v)
    step = math.ceil(n / limit)
    ss, ee, vv = [], [], []
    for i in range(0, n, step):
        j = min(n, i + step)
        ss.append(s[i])
        ee.append(e[j - 1])
        vv.append(sum(v[i:j]) / (j - i))
    return ss, ee, vv


def chromosome_data(path: Path, chrom: str, start: int | None = None,
                    end: int | None = None) -> dict:
    """Values of one text coverage file for ``chrom`` (optionally a range).

    Returns ``{"kind", "chr", "starts", "ends", "values", "downsampled"}``
    with 0-based half-open coordinates; ``chr`` is the name as written in
    the file. Raises ValueError for unsupported or unreadable files.
    """
    kind = text_kind(path)
    if not kind:
        raise ValueError("不支援的檔案")
    data = _parsed(path, kind)
    hit = data.get(_chrom_key(chrom))
    if hit is None:
        return {"kind": kind, "chr": chrom, "starts": [], "ends": [], "values": [], "downsampled": False}
    name, s, e, v = hit
    lo, hi = 0, len(s)
    if start is not None:
        # Features ending after `start`: ends are not sorted in general,
        # but bins/segments do not nest, so search the starts with margin.
        lo = max(0, bisect.bisect_left(s, start) - 1)
    if end is not None:
        hi = bisect.bisect_right(s, end)
    ss, ee, vv = _downsample(s[lo:hi], e[lo:hi], v[lo:hi], MAX_FEATURES)
    return {
        "kind": kind,
        "chr": name,
        "starts": ss,
        "ends": ee,
        "values": [round(x, 4) for x in vv],
        "downsampled": len(ss) < hi - lo,
    }


def clear_cache() -> None:
    with _cache_lock:
        _cache.clear()
        _baf_cache.clear()


# ── B-allele frequency from the small-variant VCF ─────────────────────
#
# BAF = ALT reads / (REF + ALT reads) at biallelic PASS SNVs. The VCF only
# holds variant sites (het and hom-alt), so:
#   * folded BAF = 0.5 + |BAF − 0.5|: het ≈ 0.5, hom-alt ≈ 1. A deletion
#     (one copy left) or LOH has no het sites, so only the top band stays.
#   * het fraction = share of sites with 0.2 ≤ BAF ≤ 0.8 over consecutive
#     runs of sites: ≈0.5–0.7 normally, ≈0 across a deletion or LOH (and
#     on a male chrX). Averaging does not blur it when zoomed out.

BAF_MIN_DEPTH = 10
HET_LOW, HET_HIGH = 0.2, 0.8
_BAF_CACHE_SIZE = 4
_baf_cache: "OrderedDict[tuple, dict]" = OrderedDict()


def baf_kind(path: Path) -> bool:
    return path.name.endswith((".hard-filtered.vcf.gz", ".ensemble.fixed.vcf.gz"))


def _bcftools(vcf: Path) -> list[str]:
    binary = os.environ.get("BCFTOOLS_BIN", "bcftools")
    if shutil.which(binary):
        return [binary]
    from .. import default_paths
    sif_raw = os.environ.get("NGS_UI_BCFTOOLS_SIF") or os.environ.get("BCFTOOLS_SIF", "")
    sif = Path(sif_raw) if sif_raw else default_paths.container("bcftools_1.23.1.sif")
    if sif.is_file() and shutil.which("apptainer"):
        return ["apptainer", "exec", "--bind", str(vcf.resolve().parent), str(sif), "bcftools"]
    raise ValueError("找不到 bcftools")


def _query_vcf(vcf: Path, chrom: str) -> list[str]:
    """Lines ``POS<TAB>AD[<TAB>AD…]`` for biallelic PASS SNVs on ``chrom``."""
    base = _bcftools(vcf)
    names = [chrom]
    key = _chrom_key(chrom)
    names += [f"chr{key}", key] if key != "M" else ["chrM", "MT"]
    last_err = ""
    ran = False
    for name in dict.fromkeys(names):
        try:
            proc = subprocess.run(
                base + ["query", "-r", name,
                        "-i", 'TYPE="snp" && N_ALT=1 && (FILTER="PASS" || FILTER=".")',
                        "-f", "%POS[\\t%AD]\\n", str(vcf)],
                capture_output=True, text=True, timeout=120, check=False,
            )
        except (OSError, subprocess.TimeoutExpired) as exc:
            raise ValueError(f"bcftools 執行失敗：{exc}") from exc
        if proc.returncode == 0:
            ran = True
            if proc.stdout.strip():
                return proc.stdout.splitlines()
            continue
        lines = (proc.stderr or "").strip().splitlines()
        last_err = lines[-1] if lines else f"exit {proc.returncode}"
    if ran:
        return []
    raise ValueError(f"bcftools query 失敗：{last_err}")


def _site_baf(fields: list[str]) -> float | None:
    """Best sample column (largest REF+ALT depth) → BAF, or None."""
    best = None
    for ad in fields:
        parts = ad.split(",")
        if len(parts) < 2:
            continue
        try:
            ref, alt = int(parts[0]), int(parts[1])
        except ValueError:
            continue
        depth = ref + alt
        if best is None or depth > best[0]:
            best = (depth, alt)
    if best is None or best[0] < BAF_MIN_DEPTH:
        return None
    return best[1] / best[0]


def baf_data(vcf: Path, chrom: str) -> dict:
    """Folded BAF points and het-fraction runs for one chromosome."""
    if not baf_kind(vcf):
        raise ValueError("不支援的檔案")
    st = vcf.stat()
    key = (str(vcf), st.st_size, st.st_mtime_ns, _chrom_key(chrom))
    with _cache_lock:
        hit = _baf_cache.get(key)
        if hit is not None:
            _baf_cache.move_to_end(key)
            return hit
    pos: list[int] = []
    baf: list[float] = []
    for line in _query_vcf(vcf, chrom):
        fields = line.split("\t")
        try:
            p = int(fields[0])
        except (ValueError, IndexError):
            continue
        b = _site_baf(fields[1:])
        if b is not None:
            pos.append(p)
            baf.append(b)
    order = sorted(range(len(pos)), key=pos.__getitem__)
    pos = [pos[i] for i in order]
    baf = [baf[i] for i in order]
    # Points: thin evenly rather than average (averaging would mix bands).
    step = max(1, math.ceil(len(pos) / MAX_FEATURES))
    p_starts = [pos[i] - 1 for i in range(0, len(pos), step)]
    p_vals = [round(0.5 + abs(baf[i] - 0.5), 3) for i in range(0, len(pos), step)]
    # Het fraction over runs of consecutive sites; denser data (WGS) gets
    # longer runs so the curve stays smooth.
    span_mb = (pos[-1] - pos[0]) / 1e6 if len(pos) > 1 else 0
    run = 50 if span_mb and len(pos) / span_mb >= 100 else 10
    h_starts, h_ends, h_vals = [], [], []
    for i in range(0, len(pos), run):
        chunk = baf[i:i + run]
        if len(chunk) < max(3, run // 2):
            continue
        het = sum(1 for b in chunk if HET_LOW <= b <= HET_HIGH)
        h_starts.append(pos[i] - 1)
        h_ends.append(pos[min(i + run, len(pos)) - 1])
        h_vals.append(round(het / len(chunk), 3))
    data = {
        "kind": "vcf_baf", "chr": chrom, "sites": len(pos),
        "points": {"starts": p_starts, "values": p_vals},
        "het": {"starts": h_starts, "ends": h_ends, "values": h_vals, "run": run},
    }
    with _cache_lock:
        _baf_cache[key] = data
        _baf_cache.move_to_end(key)
        while len(_baf_cache) > _BAF_CACHE_SIZE:
            _baf_cache.popitem(last=False)
    return data
