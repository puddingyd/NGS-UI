"""Research-only flank rescue for in-house WES (P/LP sites beside the target).

The in-house secondary pipeline calls variants only inside the capture BED
(Illumina Exome v1.2, no padding), so variants a few bases outside a target
-- 5'UTR, splice and near-intron sites -- are never called (example: TH
c.-70G>A, 19 bp past the target end).  Flank rescue calls the bases beside
the target again, restricted to known ClinVar pathogenic / likely pathogenic
alleles (ClinVar is the condition, not what is rescued).

For an in-house WES case started with Research-only, the tertiary worker:

1. reads the site list built here: ClinVar P/LP (not conflicting, any review
   status) outside the original target BED but within ``PAD`` (100 bp) of it;
2. calls those windows from the secondary BAM with the same callers as the
   secondary pipeline -- GATK HaplotypeCaller (on a BQSR-applied window BAM,
   since the secondary HaplotypeCaller applied the recalibration table on the
   fly) and DeepVariant (Google CPU build of the version inside Parabricks
   4.4.0, WES model, on the original BAM) -- and merges them exactly like the
   secondary ``BCFTOOLS_ENSEMBLE`` step;
3. keeps only records whose allele equals a ClinVar P/LP allele and that one
   caller genotyped as carrying it.

The result is a small ``{pseudo}.ensemble.fixed.vcf.gz`` in a job-private
shadow input directory; a separate best-effort tertiary Nextflow run annotates
it and its 03 TSV is published to 08_postprocessing as
``{LIS}.flank_rescue.acmg.tsv``.  Nothing in the secondary output or the
case's 00-07 directories is written.

Named "ClinVar rescue" (``clinvar_rescue``) in v10.110-v10.117: results with
the old file names are still read, the old ``NGS_UI_CLINVAR_RESCUE_*``
environment variables still apply, and a re-run removes the old files.
"""
from __future__ import annotations

import csv
import fcntl
import gzip
import hashlib
import json
import os
import re
import shutil
import subprocess
import tempfile
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Callable, Iterable

from .. import default_paths

PAD = 100            # bases beyond the capture target searched for ClinVar sites
WINDOW = 100         # calling window on each side of a site
BQSR_PADDING = 200   # extra reads kept around each window for the assembly
SITES_SCHEMA = 1
DV_VERSION = "1.6.1"   # Google DeepVariant matching Parabricks 4.4.0 (secondary)
PSEUDO_SUFFIX = "-flank-rescue"
RESULT_NAMES = ("flank_rescue.acmg.tsv", "flank_rescue.annotated.tsv", "flank_rescue.json")
# v10.110-v10.117 names: still read, removed when the case is re-run.
LEGACY_RESULT_NAMES = ("clinvar_rescue.acmg.tsv", "clinvar_rescue.annotated.tsv", "clinvar_rescue.json")
MANAGED_NAMES = set(RESULT_NAMES) | set(LEGACY_RESULT_NAMES)

_PLP_RE = re.compile(r"(^|[|,_/])(pathogenic|likely_pathogenic)", re.I)
_BASES = re.compile(r"^[ACGTN]+$")

Runner = Callable[[list[str]], None]


# --------------------------------------------------------------------- paths
def _env(name: str) -> str:
    """NGS_UI_FLANK_RESCUE_<name>, else the pre-v10.118 NGS_UI_CLINVAR_RESCUE_<name>."""
    for prefix in ("NGS_UI_FLANK_RESCUE_", "NGS_UI_CLINVAR_RESCUE_"):
        value = (os.environ.get(prefix + name) or "").strip()
        if value:
            return value
    return ""


def _first_existing(env: str, candidates: Iterable[str]) -> Path:
    value = _env(env)
    if value:
        return Path(value)
    candidates = list(candidates)
    for candidate in candidates:
        if Path(candidate).exists():
            return Path(candidate)
    return Path(candidates[0])


REFERENCE_DIRS = ("/datalake_Intermediate/pipeline/reference/hg38",
                  "/home/datalake_Intermediate/pipeline/reference/hg38",
                  "/home/pipeline/reference/hg38")
PIPELINE_CODE_DIRS = ("/datalake_Intermediate/pipeline/pipeline_code",
                      "/home/datalake_Intermediate/pipeline/pipeline_code",
                      "/home/pipeline/pipeline_code")


def target_bed() -> Path:
    return _first_existing("TARGET_BED",
                           (f"{d}/Illumina_Exome_TargetedRegions_v1.2.hg38.bed" for d in REFERENCE_DIRS))


def fasta() -> Path:
    return _first_existing("FASTA",
                           (f"{d}/Homo_sapiens_assembly38.fasta" for d in REFERENCE_DIRS))


def ploidy_file() -> Path:
    return _first_existing("PLOIDY",
                           (f"{d}/sex_ploidy_GRCh38.txt" for d in REFERENCE_DIRS))


def haploid_awk() -> Path:
    return _first_existing("HAPLOID_AWK",
                           (f"{d}/scripts/haploid_het.awk" for d in PIPELINE_CODE_DIRS))


def sites_dir() -> Path:
    value = _env("DIR")
    return Path(value) if value else default_paths.biotools_dir() / "flank_rescue"


def clinvar_vcf() -> Path:
    value = (os.environ.get("NGS_UI_CLINVAR_LATEST_VCF") or "").strip()
    if value:
        return Path(value)
    directory = (os.environ.get("NGS_UI_CLINVAR_LATEST_DIR") or "").strip()
    base = Path(directory) if directory else default_paths.biotools_dir() / "clinvar_latest"
    return base / "clinvar.vcf.gz"


def image(name: str, env: str) -> Path:
    value = (os.environ.get(env) or "").strip()
    return Path(value) if value else default_paths.container(name)


def gatk_image() -> Path:
    return image("gatk_4.6.2.0.sif", "NGS_UI_GATK_SIF")


def deepvariant_image() -> Path:
    return image(f"deepvariant_{DV_VERSION}.sif", "NGS_UI_DEEPVARIANT_SIF")


def bcftools_image() -> Path:
    return image("bcftools_1.23.1.sif", "NGS_UI_BCFTOOLS_SIF")


def threads() -> int:
    try:
        value = int(_env("THREADS") or 0)
    except ValueError:
        value = 0
    return value if value > 0 else max(1, min(8, os.cpu_count() or 1))


def pseudo_id(source_sample_id: str) -> str:
    return f"{source_sample_id}{PSEUDO_SUFFIX}"


# ---------------------------------------------------------------- site list
def _file_signature(path: Path) -> dict:
    try:
        stat = path.stat()
    except OSError:
        return {"missing": True}
    return {"size": stat.st_size, "mtime_ns": stat.st_mtime_ns}


def _md5(path: Path) -> str:
    digest = hashlib.md5()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _norm_chrom(chrom: str) -> str:
    chrom = chrom.strip()
    return chrom if chrom.startswith("chr") else f"chr{chrom}"


def merge_intervals(intervals: Iterable[tuple[int, int]]) -> list[list[int]]:
    out: list[list[int]] = []
    for start, end in sorted(intervals):
        if out and start <= out[-1][1]:
            out[-1][1] = max(out[-1][1], end)
        else:
            out.append([start, end])
    return out


def read_bed(path: Path) -> dict[str, list[list[int]]]:
    raw: dict[str, list[tuple[int, int]]] = {}
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                continue
            raw.setdefault(_norm_chrom(fields[0]), []).append((int(fields[1]), int(fields[2])))
    return {chrom: merge_intervals(items) for chrom, items in raw.items()}


def _distance(intervals: list[list[int]], starts: list[int], pos0: int, length: int) -> int | None:
    """Distance in bases from [pos0, pos0+length) to the nearest interval
    (0 = overlaps), or None when the chromosome has no interval."""
    import bisect
    if not intervals:
        return None
    end0 = pos0 + length
    i = bisect.bisect_right(starts, pos0) - 1
    best = None
    for j in (i, i + 1):
        if 0 <= j < len(intervals):
            start, end = intervals[j]
            if start < end0 and pos0 < end:
                return 0
            gap = pos0 - end + 1 if pos0 >= end else start - end0 + 1
            best = gap if best is None else min(best, gap)
    return best


def is_plp(clnsig: str) -> bool:
    return bool(clnsig) and "onflicting" not in clnsig and bool(_PLP_RE.search(clnsig))


def _info(info: str) -> dict[str, str]:
    out = {}
    for item in info.split(";"):
        key, _, value = item.partition("=")
        out[key] = value
    return out


def build_sites(*, clinvar: Path, bed: Path, out_dir: Path, pad: int = PAD) -> dict:
    """Write sites.tsv, windows.bed and manifest.json (atomically) to out_dir."""
    targets = read_bed(bed)
    starts = {chrom: [s for s, _e in items] for chrom, items in targets.items()}
    release = ""
    sites: list[tuple] = []
    counts = {"plp": 0, "in_target": 0, "outside_pad": 0, "kept": 0}
    opener = gzip.open if str(clinvar).endswith(".gz") else open
    with opener(clinvar, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                if line.startswith("##fileDate="):
                    release = line.strip().split("=", 1)[1]
                continue
            fields = line.rstrip("\n").split("\t", 8)
            if len(fields) < 8:
                continue
            chrom, pos, vid, ref, alt = _norm_chrom(fields[0]), fields[1], fields[2], fields[3], fields[4]
            if chrom in ("chrM", "chrMT") or not _BASES.match(ref) or not _BASES.match(alt):
                continue
            info = _info(fields[7])
            if not is_plp(info.get("CLNSIG", "")):
                continue
            counts["plp"] += 1
            pos0 = int(pos) - 1
            distance = _distance(targets.get(chrom, []), starts.get(chrom, []), pos0, len(ref))
            if distance == 0:
                counts["in_target"] += 1
                continue
            if distance is None or distance > pad:
                counts["outside_pad"] += 1
                continue
            gene = info.get("GENEINFO", "").split("|")[0].split(":")[0]
            mc = ",".join(item.split("|")[-1] for item in info.get("MC", "").split(",") if item)
            sites.append((chrom, int(pos), ref, alt, vid, info.get("CLNSIG", ""), gene, mc, distance))
    counts["kept"] = len(sites)
    windows: dict[str, list[tuple[int, int]]] = {}
    for chrom, pos, ref, _alt, *_rest in sites:
        windows.setdefault(chrom, []).append((max(0, pos - 1 - WINDOW), pos - 1 + len(ref) + WINDOW))
    out_dir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".build-", dir=out_dir) as tmp_name:
        tmp = Path(tmp_name)
        with (tmp / "sites.tsv").open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(["CHROM", "POS", "REF", "ALT", "VARIATION_ID", "CLNSIG", "GENE", "MC", "DISTANCE"])
            for row in sorted(sites, key=lambda r: (_chrom_order(r[0]), r[1], r[2], r[3])):
                writer.writerow(row)
        with (tmp / "windows.bed").open("w", encoding="utf-8") as handle:
            for chrom in sorted(windows, key=_chrom_order):
                for start, end in merge_intervals(windows[chrom]):
                    handle.write(f"{chrom}\t{start}\t{end}\n")
        manifest = {
            "schema": SITES_SCHEMA, "pad": pad, "window": WINDOW,
            "clinvar_vcf": str(clinvar), "clinvar_signature": _file_signature(clinvar),
            "clinvar_release": release, "target_bed": str(bed), "target_bed_md5": _md5(bed),
            "counts": counts,
            "built_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        }
        (tmp / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        for name in ("sites.tsv", "windows.bed", "manifest.json"):   # manifest last
            os.replace(tmp / name, out_dir / name)
    return manifest


def _chrom_order(chrom: str) -> tuple:
    name = chrom[3:] if chrom.startswith("chr") else chrom
    return (0, int(name), "") if name.isdigit() else (1, 0, name)


def read_manifest(directory: Path | None = None) -> dict:
    try:
        value = json.loads(((directory or sites_dir()) / "manifest.json").read_text(encoding="utf-8"))
        return value if isinstance(value, dict) else {}
    except (OSError, json.JSONDecodeError):
        return {}


def sites_current(directory: Path | None = None, *, clinvar: Path | None = None,
                  bed: Path | None = None) -> bool:
    directory = directory or sites_dir()
    manifest = read_manifest(directory)
    if manifest.get("schema") != SITES_SCHEMA or manifest.get("pad") != PAD:
        return False
    if not all((directory / name).is_file() for name in ("sites.tsv", "windows.bed")):
        return False
    clinvar = clinvar or clinvar_vcf()
    bed = bed or target_bed()
    return (manifest.get("clinvar_signature") == _file_signature(clinvar)
            and manifest.get("target_bed") == str(bed))


def ensure_sites(directory: Path | None = None, *, clinvar: Path | None = None,
                 bed: Path | None = None, log: Callable[[str], None] = print) -> dict:
    """Rebuild the site list when ClinVar or the target BED changed."""
    directory = directory or sites_dir()
    clinvar = clinvar or clinvar_vcf()
    bed = bed or target_bed()
    if sites_current(directory, clinvar=clinvar, bed=bed):
        return read_manifest(directory)
    for label, path in (("ClinVar VCF", clinvar), ("target BED", bed)):
        if not path.is_file():
            raise FileNotFoundError(f"{label} not found: {path}")
    directory.mkdir(parents=True, exist_ok=True)
    with (directory / ".build.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if sites_current(directory, clinvar=clinvar, bed=bed):
            return read_manifest(directory)
        started = time.monotonic()
        manifest = build_sites(clinvar=clinvar, bed=bed, out_dir=directory)
        log(f"[flank-rescue] site list rebuilt: {manifest['counts']['kept']} sites "
            f"(ClinVar {manifest['clinvar_release']}) in {time.monotonic() - started:.0f}s")
        return manifest


def load_sites(directory: Path | None = None) -> dict[tuple[str, int, str, str], dict]:
    directory = directory or sites_dir()
    out = {}
    with (directory / "sites.tsv").open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            out[(row["CHROM"], int(row["POS"]), row["REF"], row["ALT"])] = row
    return out


# ------------------------------------------------------------------- calling
def secondary_sex(input_dir: Path, source_sample_id: str) -> str:
    """Sex the secondary ensemble used: M only for M/MALE, else F (as the
    secondary BCFTOOLS_ENSEMBLE step treats unknown)."""
    sheet = Path(input_dir).parent / "samplesheet.csv"
    try:
        with sheet.open(encoding="utf-8", newline="") as handle:
            for row in csv.DictReader(handle):
                if (row.get("sample") or "").strip() == source_sample_id:
                    value = (row.get("sex") or "").strip().upper()
                    return "M" if value in ("M", "MALE") else "F"
    except OSError:
        pass
    return "F"


def _binds(paths: Iterable[Path]) -> list[str]:
    # Same path inside and outside: commands use these exact (unresolved) paths.
    dirs = sorted({str(Path(p)) for p in paths})
    kept: list[str] = []
    for d in dirs:
        if not any(d == k or d.startswith(k.rstrip("/") + "/") for k in kept):
            kept.append(d)
    return kept


def apptainer(image_path: Path, binds: Iterable[Path], args: list[str]) -> list[str]:
    command = ["apptainer", "exec"]
    for bind in _binds(binds):
        command += ["--bind", bind]
    return command + [str(image_path), *args]


def ensemble_script(*, pseudo: str, sex: str) -> str:
    """The secondary BCFTOOLS_ENSEMBLE steps (pipeline_code postprocessing.nf),
    for two caller VCFs named dv.vcf.gz / hc.vcf.gz in the working directory."""
    return f"""set -euo pipefail
export BCFTOOLS_PLUGINS=/usr/local/libexec/bcftools
echo "{pseudo}_DV" > rename_dv.txt
echo "{pseudo}_HC" > rename_hc.txt
bcftools reheader -s rename_dv.txt dv.vcf.gz -o rn_dv.vcf.gz
bcftools reheader -s rename_hc.txt hc.vcf.gz -o rn_hc.vcf.gz
for c in dv hc; do
  bcftools view -h rn_$c.vcf.gz \\
    | sed 's/##FORMAT=<ID=AD,Number=[^,]*,/##FORMAT=<ID=AD,Number=R,/' \\
    | sed 's/##FORMAT=<ID=PL,Number=[^,]*,/##FORMAT=<ID=PL,Number=G,/' > hdr_$c.txt
  bcftools reheader -h hdr_$c.txt rn_$c.vcf.gz -o fx_$c.vcf.gz
done
bcftools norm -m -any fx_dv.vcf.gz -O u -o norm_dv.bcf
bcftools view -i 'GT="alt"' norm_dv.bcf -O z -o temp_dv.vcf.gz
bcftools index --tbi temp_dv.vcf.gz
bcftools norm -m -any fx_hc.vcf.gz -O z -o temp_hc.vcf.gz
bcftools index --tbi temp_hc.vcf.gz
bcftools merge --merge all -O z -o ensemble.raw.vcf.gz temp_dv.vcf.gz temp_hc.vcf.gz
bcftools index --tbi ensemble.raw.vcf.gz
echo "{pseudo}_DV {sex}" > sample_sex.txt
echo "{pseudo}_HC {sex}" >> sample_sex.txt
FIX_IN=ensemble.raw.vcf.gz
if [ "{sex}" = "M" ]; then
  ( set -o pipefail
    bcftools view ensemble.raw.vcf.gz | awk -v SEX=M -f haploid_het.awk ploidy.txt - \\
      | bcftools view -O z -o ensemble.hh.vcf.gz - )
  FIX_IN=ensemble.hh.vcf.gz
fi
bcftools +fixploidy $FIX_IN -O z -o ensemble.fixed.vcf.gz -- -s sample_sex.txt -p ploidy.txt
bcftools norm -f reference.fasta -m -any ensemble.fixed.vcf.gz -O z -o ensemble.norm.vcf.gz
"""


def _gt_has_alt(value: str) -> bool:
    gt = value.split(":", 1)[0]
    return any(allele not in ("0", ".") for allele in re.split(r"[/|]", gt))


def filter_to_sites(src: Path, dst: Path, sites: dict[tuple[str, int, str, str], dict]) -> list[dict]:
    """Copy header + records whose allele is a ClinVar P/LP site and that at
    least one caller genotyped as carrying it.  Returns the kept records."""
    kept: list[dict] = []
    opener = gzip.open if str(src).endswith(".gz") else open
    with opener(src, "rt", encoding="utf-8") as handle, dst.open("w", encoding="utf-8") as out:
        samples: list[str] = []
        for line in handle:
            if line.startswith("#"):
                if line.startswith("#CHROM"):
                    samples = line.rstrip("\n").split("\t")[9:]
                out.write(line)
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 10:
                continue
            key = (_norm_chrom(fields[0]), int(fields[1]), fields[3], fields[4])
            site = sites.get(key)
            if site is None:
                continue
            calls = fields[9:]
            if not any(_gt_has_alt(call) for call in calls):
                continue
            out.write(line if line.endswith("\n") else line + "\n")
            fmt = fields[8].split(":")
            per_caller = {}
            for name, call in zip(samples, calls):
                values = dict(zip(fmt, call.split(":")))
                per_caller[name.rsplit("_", 1)[-1]] = {k: values.get(k, "") for k in ("GT", "DP", "AD")}
            kept.append({
                "id": f"{key[0]}-{key[1]}-{key[2]}-{key[3]}",
                "chrom": key[0], "pos": key[1], "ref": key[2], "alt": key[3],
                "gene": site.get("GENE", ""), "clnsig": site.get("CLNSIG", ""),
                "variation_id": site.get("VARIATION_ID", ""),
                "distance": int(site.get("DISTANCE") or 0), "callers": per_caller,
            })
    return kept


def _subprocess_runner(command: list[str]) -> None:
    proc = subprocess.run(command, check=False, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, text=True, errors="replace")
    if proc.returncode != 0:
        tail = "\n".join(proc.stdout.splitlines()[-30:])
        raise RuntimeError(f"command failed (exit {proc.returncode}): {' '.join(command[:6])} ...\n{tail}")


def call_sample(
    *,
    source_sample_id: str,
    input_dir: Path,
    out_dir: Path,
    sites: dict | None = None,
    sites_directory: Path | None = None,
    runner: Runner = _subprocess_runner,
    log: Callable[[str], None] = print,
) -> dict:
    """Call one in-house WES case at the rescue windows.

    Writes ``out_dir/04_snv_indel/{pseudo}.ensemble.fixed.vcf.gz`` (+ .tbi)
    when at least one ClinVar allele was called; returns a summary dict.
    The secondary BAM and every reference file are only read.
    """
    started = time.monotonic()
    sites_directory = sites_directory or sites_dir()
    sites = sites if sites is not None else load_sites(sites_directory)
    windows = sites_directory / "windows.bed"
    input_dir = Path(input_dir)
    bam = input_dir / "02_alignment" / f"{source_sample_id}.aligned.sorted.bam"
    recal = input_dir / "02_alignment" / f"{source_sample_id}.recal.txt"
    ref = fasta()
    resources = {"BAM": bam, "BAM index": Path(str(bam) + ".bai"), "recalibration table": recal,
                 "reference FASTA": ref, "FASTA index": Path(str(ref) + ".fai"),
                 "FASTA dictionary": ref.with_suffix(".dict"),
                 "ploidy file": ploidy_file(), "haploid_het.awk": haploid_awk(),
                 "GATK image": gatk_image(), "DeepVariant image": deepvariant_image(),
                 "bcftools image": bcftools_image(), "rescue windows": windows}
    missing = [f"{label} ({path})" for label, path in resources.items() if not path.exists()]
    if missing:
        raise FileNotFoundError("missing: " + "; ".join(missing))
    pseudo = pseudo_id(source_sample_id)
    sex = secondary_sex(input_dir, source_sample_id)
    work = Path(out_dir) / ".work"
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True)
    # Fixed names inside the work dir keep the container commands simple.
    shutil.copyfile(ploidy_file(), work / "ploidy.txt")
    shutil.copyfile(haploid_awk(), work / "haploid_het.awk")
    shutil.copyfile(windows, work / "windows.bed")
    binds = [work, bam.parent, ref.parent]
    n = threads()

    step = time.monotonic()
    runner(apptainer(gatk_image(), binds, [
        "gatk", "--java-options", "-Xmx4g", "ApplyBQSR", "-R", str(ref), "-I", str(bam),
        "--bqsr-recal-file", str(recal), "-L", str(work / "windows.bed"),
        "--interval-padding", str(BQSR_PADDING), "-O", str(work / "bqsr.bam")]))
    runner(apptainer(gatk_image(), binds, [
        "gatk", "--java-options", "-Xmx8g", "HaplotypeCaller", "-R", str(ref),
        "-I", str(work / "bqsr.bam"), "-L", str(work / "windows.bed"),
        "-G", "StandardAnnotation", "-G", "StandardHCAnnotation",
        "-O", str(work / "hc.vcf.gz")]))
    hc_seconds = time.monotonic() - step
    step = time.monotonic()
    runner(apptainer(deepvariant_image(), binds, [
        "/opt/deepvariant/bin/run_deepvariant", "--model_type=WES", f"--ref={ref}",
        f"--reads={bam}", f"--regions={work / 'windows.bed'}",
        f"--output_vcf={work / 'dv.vcf.gz'}", f"--num_shards={n}",
        f"--intermediate_results_dir={work / 'dv_tmp'}"]))
    dv_seconds = time.monotonic() - step
    os.symlink(ref, work / "reference.fasta")
    os.symlink(Path(str(ref) + ".fai"), work / "reference.fasta.fai")
    (work / "ensemble.sh").write_text(ensemble_script(pseudo=pseudo, sex=sex), encoding="utf-8")
    runner(apptainer(bcftools_image(), binds, ["bash", "-c", f"cd {work} && bash ensemble.sh"]))

    kept = filter_to_sites(work / "ensemble.norm.vcf.gz", work / "rescue.vcf", sites)
    vcf_dir = Path(out_dir) / "04_snv_indel"
    vcf = vcf_dir / f"{pseudo}.ensemble.fixed.vcf.gz"
    if kept:
        vcf_dir.mkdir(parents=True, exist_ok=True)
        runner(apptainer(bcftools_image(), [work, vcf_dir], [
            "bash", "-c", f"bcftools view {work / 'rescue.vcf'} -O z -o {vcf} && bcftools index --tbi {vcf}"]))
    summary = {
        "source_sample_id": source_sample_id, "pseudo_sample_id": pseudo, "sex": sex,
        "sites_tested": len(sites), "called": len(kept), "variants": kept,
        "vcf": str(vcf) if kept else "",
        "seconds": {"haplotypecaller": round(hc_seconds), "deepvariant": round(dv_seconds),
                    "total": round(time.monotonic() - started)},
        "tools": {"gatk": str(gatk_image()), "deepvariant": str(deepvariant_image()),
                  "bcftools": str(bcftools_image()), "deepvariant_version": DV_VERSION},
    }
    shutil.rmtree(work, ignore_errors=True)
    log(f"[flank-rescue] {source_sample_id}: {len(kept)} ClinVar P/LP site(s) called "
        f"from {len(sites)} ({summary['seconds']['total']}s; HC {round(hc_seconds)}s, DV {round(dv_seconds)}s)")
    return summary


# ------------------------------------------------------------ platform side
_ROWS_CACHE: dict[str, tuple[tuple, list[dict]]] = {}


def annotated_path(post_dir: Path, sample_id: str) -> Path:
    """``{SID}.flank_rescue.annotated.tsv``; a case last run in v10.110-v10.117
    only has ``{SID}.clinvar_rescue.annotated.tsv``, which is used instead."""
    path = Path(post_dir) / f"{sample_id}.flank_rescue.annotated.tsv"
    legacy = Path(post_dir) / f"{sample_id}.clinvar_rescue.annotated.tsv"
    if not path.exists() and legacy.exists():
        return legacy
    return path


def review_rescue_path(review_tsv: Path) -> Path | None:
    """The annotated rescue TSV beside ``{SID}.snv_indel.review.tsv``."""
    review_tsv = Path(review_tsv)
    suffix = ".snv_indel.review.tsv"
    if not review_tsv.name.endswith(suffix):
        return None
    return annotated_path(review_tsv.parent, review_tsv.name[: -len(suffix)])


def read_rows(path: Path | None) -> list[dict]:
    """Rows of an annotated rescue TSV (cached by size and mtime)."""
    if path is None:
        return []
    try:
        stat = Path(path).stat()
    except OSError:
        return []
    signature = (stat.st_size, stat.st_mtime_ns)
    cached = _ROWS_CACHE.get(str(path))
    if cached and cached[0] == signature:
        return cached[1]
    with Path(path).open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    _ROWS_CACHE[str(path)] = (signature, rows)
    return rows


def row_id(row: dict) -> str:
    """Variant id as the SNV adapter builds it (CHROM-POS-REF-ALT)."""
    return "-".join(str(row.get(k) or "").strip() for k in ("CHROM", "POS", "REF", "ALT"))


def sample_rows(sample_id: str) -> list[dict]:
    from . import sample_layout
    post = sample_layout.state_dir(sample_id)
    return read_rows(annotated_path(post, sample_id))


def rescued_ids(sample_id: str) -> set[str]:
    return {row_id(row) for row in sample_rows(sample_id)}


def mark_variants(variants: dict, sample_id: str) -> None:
    ids = rescued_ids(sample_id)
    if not ids:
        return
    for vid in ids & set(variants):
        variants[vid]["flank_rescue"] = True
