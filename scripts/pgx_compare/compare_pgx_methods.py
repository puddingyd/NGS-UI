#!/usr/bin/env python3
"""Compare PGx calls for one DRAGEN WGS sample by four routes (read-only).

  orig   the published in-house result (07_pgx/{ID}.pharmcat.report.json, pgx.tsv)
  A0     GATK HaplotypeCaller on the BAM exactly like PGX_GVCF, no filter
         (should reproduce orig; checks that the re-run matches the pipeline)
  A      the same calls with a genotype-quality filter (--min-gq / --min-dp)
  *.m0   A0 / A again with --max-mnp-distance 0 (GATK default). PGX_GVCF uses 1,
         which MERGES adjacent SNPs into one MNP record; PharmCAT positions are
         single SNPs, so the merged record does not match them
  B      DRAGEN's own hard-filtered gVCF at the PharmCAT positions; calls whose
         FILTER is not PASS are handled like the DRAGEN star allele caller
  C      DRAGEN targeted.json

PharmCAT (A0, A, B) uses the same outside calls as the pipeline
(07_pgx/{ID}.outside_calls.tsv: StellarPGx CYP2D6, OptiType HLA-A/B), so
those genes are not called from the VCF. PharmCAT does not call MT-RNR1;
orig takes it from pgx.tsv.

Nothing under the sample or run directories is written; all work goes to
--out (default /tmp/pgx_compare/{ID}). Standard library only; tools run in
the pipeline's Apptainer images. Run from the NGS-UI checkout to reuse the
platform's genotype comparison rules (otherwise a simpler fallback is used).
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

GENES = (
    "ABCG2", "CACNA1S", "CFTR", "CYP2B6", "CYP2C19", "CYP2C9", "CYP2D6",
    "CYP3A5", "CYP4F2", "DPYD", "G6PD", "HLA-A", "HLA-B", "MT-RNR1",
    "NAT2", "NUDT15", "RYR1", "SLCO1B1", "TPMT", "UGT1A1", "VKORC1",
)
OUTSIDE = {"CYP2D6": "StellarPGx", "HLA-A": "OptiType", "HLA-B": "OptiType"}
STAR = {"CYP2B6", "CYP2C19", "CYP2C9", "CYP2D6", "CYP3A5", "CYP4F2", "NUDT15", "TPMT", "UGT1A1"}
SYMBOLIC = {"<NON_REF>", "<*>", "<X>"}
TERTIARY_ROOTS = ("/datalake_Intermediate/pipeline/tertiary_output",
                  "/home/datalake_Intermediate/pipeline/tertiary_output")
REF_DIRS = ("/home/pipeline/reference/hg38", "/datalake_Intermediate/pipeline/reference/hg38")
SIF_DIRS = ("/home/pipeline/reference/hg38/ngs_ui/containers",
            "/datalake_Intermediate/pipeline/reference/hg38/ngs_ui/containers",
            "/home/pipeline/nextflow_containers",
            "/datalake_Intermediate/pipeline/nextflow_containers",
            "/home/datalake_Intermediate/pipeline/nextflow_containers")
RAW_GLOBS = ("/datalake_Raw/datalake_Raw/Novaseq", "/home/datalake_Raw/Novaseq")


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


# ---------------------------------------------------------------- VCF ------
def _open(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def _alleles(gt):
    return [a for a in re.split(r"[/|]", gt)]


def _replace_gt(gt, value):
    """Same ploidy and separators, every allele set to value ('0' or '.')."""
    return re.sub(r"[^/|]+", value, gt)


def _vaf(ad):
    """Alt read fraction from FORMAT/AD (all ALT alleles together)."""
    try:
        depths = [int(x) for x in str(ad).split(",")]
    except ValueError:
        return "."
    total = sum(depths)
    return f"{sum(depths[1:]) / total:.2f}" if total and len(depths) > 1 else "."


def transform_vcf(src, dst, *, mode, rule, min_gq=0, min_dp=0, trim=False):
    """Rewrite one-sample VCF genotypes for PharmCAT.

    rule  "none"   only QUAL=inf -> 99 (PGX_GVCF does this)
          "quality" non-ref calls with GQ < min_gq or DP < min_dp fail
          "filter"  non-ref calls whose FILTER is not PASS/. fail
    mode  "ref"    failed calls become 0/0 (DRAGEN star allele caller)
          "nocall" failed calls become ./. (PharmCAT treats as missing)
    trim  keep FORMAT/GT only and drop ALT alleles the genotype does not use
          (needed for gVCF records carrying <NON_REF>).
    Returns the list of changed sites.
    """
    changed = []
    with _open(src) as fin, open(dst, "w") as fout:
        for line in fin:
            if line.startswith("#"):
                # PharmCAT's preprocessor refuses files whose header has gVCF
                # block definitions, even after the blocks were expanded.
                if not (trim and line.startswith("##GVCFBlock")):
                    fout.write(line)
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 10:
                continue
            if f[5] == "inf":
                f[5] = "99"
            keys = f[8].split(":")
            vals = f[9].split(":") + ["."] * len(keys)
            fmt = dict(zip(keys, vals))
            gt = fmt.get("GT", ".")
            nonref = any(a not in ("0", ".") for a in _alleles(gt))
            fail = False
            if nonref and rule == "quality":
                gq, dp = fmt.get("GQ", "."), fmt.get("DP", ".")
                if dp in (".", ""):
                    m = re.search(r"(?:^|;)DP=(\d+)", f[7])
                    dp = m.group(1) if m else "."
                fail = (not gq.isdigit() or int(gq) < min_gq) or (not dp.isdigit() or int(dp) < min_dp)
            elif nonref and rule == "filter":
                fail = f[6] not in ("PASS", ".")
            if fail:
                new = _replace_gt(gt, "0" if mode == "ref" else ".")
                changed.append({"chrom": f[0], "pos": int(f[1]), "ref": f[3], "alt": f[4],
                                "gt": gt, "gq": fmt.get("GQ", "."), "dp": fmt.get("DP", "."),
                                "ad": fmt.get("AD", "."), "vaf": _vaf(fmt.get("AD", ".")),
                                "filter": f[6], "new_gt": new})
                gt = new
                if "GT" in keys:
                    vals[keys.index("GT")] = gt
            if trim:
                alts = [] if f[4] == "." else f[4].split(",")
                used = sorted({int(a) for a in _alleles(gt) if a.isdigit() and int(a) > 0})
                if any(alts[i - 1] in SYMBOLIC for i in used if i - 1 < len(alts)):
                    gt, used = _replace_gt(gt, "."), []
                mapping = {0: "0"}
                kept = []
                for i in used:
                    kept.append(alts[i - 1])
                    mapping[i] = str(len(kept))
                gt = re.sub(r"\d+", lambda m: mapping.get(int(m.group()), "."), gt)
                f[4] = ",".join(kept) or "."
                f[7] = "."  # drop END= and other gVCF INFO
                f[8], f[9] = "GT", gt
                f = f[:10]
            else:
                f[9] = ":".join(vals[:len(keys)])
            fout.write("\t".join(f) + "\n")
    return changed


def mnp_records(vcf):
    """Records whose REF and ALT are equal-length multi-base substitutions."""
    out = []
    with _open(vcf) as fin:
        for line in fin:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 10:
                continue
            alts = [a for a in f[4].split(",") if not a.startswith("<")]
            if len(f[3]) > 1 and any(len(a) == len(f[3]) for a in alts):
                fmt = dict(zip(f[8].split(":"), f[9].split(":")))
                out.append(f"{f[0]}:{f[1]} {f[3]}>{f[4]} GT={fmt.get('GT', '.')} AD={fmt.get('AD', '.')}")
    return out


def positions_regions(positions_vcf, dst):
    """CHROM / START / END (1-based, inclusive) of every PharmCAT position."""
    n = 0
    with _open(positions_vcf) as fin, open(dst, "w") as fout:
        for line in fin:
            if line.startswith("#"):
                continue
            f = line.split("\t", 5)
            fout.write(f"{f[0]}\t{f[1]}\t{int(f[1]) + max(len(f[3]), 1) - 1}\n")
            n += 1
    return n


# ---------------------------------------------------------------- tools ----
class Runner:
    def __init__(self, sif_dir, binds, out):
        self.sif_dir, self.binds, self.out = sif_dir, binds, out

    def sif(self, name):
        path = Path(self.sif_dir) / name
        if not path.is_file():
            raise SystemExit(f"找不到容器 {path}")
        return path

    def run(self, image, args, *, stdout=None, label=""):
        cmd = ["apptainer", "exec", "--cleanenv"]
        for b in self.binds:
            cmd += ["-B", b]
        cmd += [str(self.sif(image)), *args]
        log(f"{label}: {' '.join(args)[:200]}")
        t = time.time()
        with open(self.out / "tools.log", "a") as err:
            err.write("\n$ " + " ".join(cmd) + "\n")
            err.flush()
            res = subprocess.run(cmd, stdout=stdout or err, stderr=err)
        if res.returncode:
            raise SystemExit(f"{label} 失敗（exit {res.returncode}），請看 {self.out / 'tools.log'}")
        log(f"{label}: 完成 {time.time() - t:.0f} 秒")


def run_pharmcat(r, vcf_gz, sample, outside, workdir, label):
    workdir.mkdir(parents=True, exist_ok=True)
    report = workdir / f"{label}.report.json"
    if report.is_file():
        log(f"PharmCAT {label}: 沿用 {report}")
        return report
    pre = workdir / "preproc"
    shutil.rmtree(pre, ignore_errors=True)
    pre.mkdir()
    r.run("pharmcat_3.2.0.sif", ["/pharmcat/pharmcat_vcf_preprocessor", "-vcf", str(vcf_gz),
                                 "-s", sample, "-o", str(pre)], label=f"PharmCAT {label} preprocessor")
    found = sorted(pre.glob("*.preprocessed.vcf.bgz"))
    if not found:
        raise SystemExit(f"PharmCAT {label}: 找不到 preprocessor 輸出")
    args = ["java", f"-Djava.io.tmpdir={workdir}", "-jar", "/pharmcat/pharmcat.jar",
            "-vcf", str(found[0]), "-s", sample, "-rs", "CPIC,DPWG", "-reporterJson",
            "-o", str(workdir), "-bf", label]
    if outside and outside.is_file():
        args[6:6] = ["-po", str(outside)]
    r.run("pharmcat_3.2.0.sif", args, label=f"PharmCAT {label}")
    found = sorted(workdir.glob(f"{label}*.report.json"))
    if not found:
        raise SystemExit(f"PharmCAT {label}: 找不到 report.json")
    if found[0] != report:
        found[0].rename(report)
    return report


# ---------------------------------------------------------------- results --
def pharmcat_genes(path):
    data = json.loads(Path(path).read_text())
    genes = data.get("genes") or {}
    out = {}

    def take(name, payload):
        if isinstance(payload, dict) and "sourceDiplotypes" in payload:
            labels = [x.get("label") for x in payload.get("sourceDiplotypes") or [] if x.get("label")]
            calls = []
            for v in payload.get("variants") or []:
                ref, call = v.get("referenceAllele"), v.get("call")
                if call and ref and call.replace("|", "/") != f"{ref}/{ref}":
                    calls.append(f"{v.get('chromosome')}:{v.get('position')} {v.get('dbSnpId') or ''} {call}")
            out.setdefault(name, {"labels": labels, "calls": calls})

    for name, payload in genes.items():
        if isinstance(payload, dict) and "sourceDiplotypes" not in payload:
            for sub, inner in payload.items():
                take(sub, inner)
        else:
            take(name, payload)
    return out


def pgx_tsv_genes(path):
    out = {}
    if not path.is_file():
        return out
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            row = dict(zip(header, line.rstrip("\n").split("\t")))
            g = row.get("GENE")
            if g and g not in out:
                out[g] = {"labels": [row.get("DIPLOTYPE") or ""], "calls": []}
    return out


def dragen_genes(path):
    data = json.loads(Path(path).read_text())
    out = {}
    for a in data.get("locusAnnotations") or []:
        if isinstance(a, dict) and a.get("gene"):
            raw = str(a.get("genotype") or "")
            sites = [str(s.get("id")) for s in a.get("missingVariantSites") or [] if isinstance(s, dict)]
            out[a["gene"]] = {"labels": [s.strip() for s in raw.split(";") if s.strip()],
                              "calls": sites, "quality": a.get("genotypeQuality"),
                              "filter": a.get("genotypeFilter")}
    return out


def _fallback_canonical(gene, label):
    value = re.sub(r"\s+", "", str(label or "")).lower()
    value = re.sub(re.escape(gene.lower()) + r"(?=\*)", "", value)
    if value in {"", ".", "./.", "unknown", "noresult", "n/a", "na"}:
        return None
    parts = []
    for p in value.split("/"):
        if p in {"reference", "ref", "wildtype", "wild-type"}:
            p = "*1" if gene in STAR else "reference"
        parts.append(p)
    return tuple(sorted(parts))


def comparer():
    """The platform's rules when run from the NGS-UI checkout."""
    for base in (Path.cwd(), *list(Path(__file__).resolve().parents)[2:3]):
        if (base / "backend/app/services/pgx_concordance.py").is_file():
            sys.path.insert(0, str(base / "backend"))
            try:
                from app.services.pgx_concordance import canonical  # noqa: E402
                return canonical, "NGS-UI pgx_concordance"
            except Exception as exc:  # pragma: no cover - depends on host
                log(f"無法載入平台比對規則（{exc}），改用簡化規則")
            break
    return _fallback_canonical, "簡化規則"


def same(canon, gene, a, b):
    sa = {c for x in a if (c := canon(gene, x)) is not None}
    sb = {c for x in b if (c := canon(gene, x)) is not None}
    if not sa or not sb:
        return None
    return bool(sa & sb)


# ---------------------------------------------------------------- main -----
def find_inputs(args):
    sid = args.sample
    ui = args.ui_id or f"{sid}-dragen"
    ui_dir = Path(args.ui_dir) if args.ui_dir else next(
        (Path(r) / ui for r in TERTIARY_ROOTS if (Path(r) / ui).is_dir()), Path(TERTIARY_ROOTS[0]) / ui)
    run_dir = Path(args.run_dir) if args.run_dir else None
    if run_dir is None:
        for src in sorted((ui_dir / "08_postprocessing").glob("*pipeline_source.json")):
            vcf = json.loads(src.read_text()).get("source_vcf_path") or ""
            vcf = vcf.replace("/home/datalake_Raw/", "/datalake_Raw/datalake_Raw/")
            if vcf and Path(vcf).parent.parent.is_dir():
                run_dir = Path(vcf).parent.parent
                break
    if run_dir is None:
        for root in RAW_GLOBS:
            hits = sorted(Path(root).glob(f"*/bam/{sid}.bam"))
            if hits:
                run_dir = hits[-1].parent.parent
                break
    if run_dir is None:
        raise SystemExit("找不到 DRAGEN run 目錄，請用 --run-dir 指定")
    ref_dir = Path(args.ref_dir) if args.ref_dir else next(
        (Path(d) for d in REF_DIRS if (Path(d) / "Homo_sapiens_assembly38.fasta").is_file()), Path(REF_DIRS[0]))
    sif_dir = Path(args.sif_dir) if args.sif_dir else next(
        (Path(d) for d in SIF_DIRS if (Path(d) / "pharmcat_3.2.0.sif").is_file()), Path(SIF_DIRS[0]))
    germ = run_dir / "other" / sid / "germline_seq"
    paths = {
        "ui_dir": ui_dir, "run_dir": run_dir, "ref_dir": ref_dir, "sif_dir": sif_dir,
        "bam": run_dir / "bam" / f"{sid}.bam",
        "gvcf": germ / f"{sid}.hard-filtered.gvcf.gz",
        "targeted": germ / f"{sid}.targeted.json",
        "fasta": ref_dir / "Homo_sapiens_assembly38.fasta",
        "positions": Path(args.positions) if args.positions else ref_dir / "tertiary/pharmcat/pharmcat_positions.vcf.gz",
        "report": ui_dir / "07_pgx" / f"{sid}.pharmcat.report.json",
        "pgx_tsv": ui_dir / "07_pgx" / f"{sid}.pgx.tsv",
        "outside": ui_dir / "07_pgx" / f"{sid}.outside_calls.tsv",
    }
    return paths


def binds_for(paths, out):
    want = []
    for p in [paths["run_dir"], paths["ui_dir"], paths["ref_dir"], out, *(paths[k] for k in
              ("bam", "gvcf", "fasta", "positions"))]:
        for q in (Path(p), Path(p).resolve()):
            d = q if q.is_dir() else q.parent
            if d.is_dir() and d not in want:
                want.append(d)
    want.sort(key=lambda p: len(p.parts))
    kept = []
    for d in want:
        if not any(d == k or k in d.parents for k in kept):
            kept.append(d)
    return [str(d) for d in kept]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sample", required=True, help="DRAGEN source sample ID，例如 26T01086")
    ap.add_argument("--ui-id", help="三級輸出資料夾名稱（預設 {ID}-dragen）")
    ap.add_argument("--ui-dir")
    ap.add_argument("--run-dir", help="DRAGEN run 目錄（預設由 pipeline_source.json 推得）")
    ap.add_argument("--ref-dir")
    ap.add_argument("--sif-dir")
    ap.add_argument("--positions", help="PharmCAT 位點 VCF（預設 ref_dir/tertiary/pharmcat/pharmcat_positions.vcf.gz）")
    ap.add_argument("--min-gq", type=int, default=20)
    ap.add_argument("--min-dp", type=int, default=10)
    ap.add_argument("--filtered-as", default="ref", help="ref、nocall 或 ref,nocall（兩種都跑）")
    ap.add_argument("--out")
    ap.add_argument("--force", action="store_true", help="重算，不沿用 --out 內既有結果")
    args = ap.parse_args(argv)

    modes = [m.strip() for m in args.filtered_as.split(",") if m.strip()]
    if not modes or any(m not in ("ref", "nocall") for m in modes):
        raise SystemExit("--filtered-as 只能是 ref、nocall 或 ref,nocall")
    sid = args.sample
    out = Path(args.out or f"/tmp/pgx_compare/{sid}").resolve()
    if args.force:
        shutil.rmtree(out, ignore_errors=True)
    out.mkdir(parents=True, exist_ok=True)
    paths = find_inputs(args)
    for k in ("bam", "gvcf", "targeted", "fasta", "positions", "report"):
        log(f"{k:10s} {paths[k]}{'' if Path(paths[k]).exists() else '  ← 不存在'}")
    missing = [k for k in ("bam", "gvcf", "targeted", "fasta", "positions") if not Path(paths[k]).exists()]
    if missing:
        raise SystemExit("缺少輸入：" + ", ".join(missing))
    if not shutil.which("apptainer"):
        raise SystemExit("找不到 apptainer")
    r = Runner(paths["sif_dir"], binds_for(paths, out), out)
    regions = out / "pharmcat_regions.tsv"
    log(f"PharmCAT 位點 {positions_regions(paths['positions'], regions)} 個")

    # ---- A: GATK HaplotypeCaller like PGX_GVCF (--max-mnp-distance 1), and
    # the same with 0 (GATK default: adjacent SNPs stay separate records)
    hcs = {}
    for suffix, mnp in (("", "1"), (".m0", "0")):
        hc = out / f"A.hc{suffix}.raw.vcf.gz"
        hcs[suffix] = hc
        if hc.is_file():
            log(f"沿用 {hc}")
            continue
        (out / "tmp").mkdir(exist_ok=True)
        r.run("gatk_4.6.2.0.sif", [
            "gatk", "--java-options", "-Xmx8g", "HaplotypeCaller",
            "-R", str(paths["fasta"]), "-I", str(paths["bam"]), "-O", str(hc),
            "-L", str(paths["positions"]), "--alleles", str(paths["positions"]),
            "-ip", "20", "--max-mnp-distance", mnp,
            "--output-mode", "EMIT_ALL_ACTIVE_SITES", "--sample-name", sid,
            "--tmp-dir", str(out / "tmp")], label=f"GATK HaplotypeCaller（--max-mnp-distance {mnp}）")

    # ---- B: DRAGEN gVCF at the PharmCAT positions, blocks expanded
    bsub = out / "B.dragen.sites.vcf"
    if not bsub.is_file():
        tmp_b = out / "B.dragen.view.vcf.gz"
        r.run("bcftools_1.23.1.sif", ["bcftools", "view", "-R", str(regions), "-Oz", "-o", str(tmp_b),
                                      str(paths["gvcf"])], label="bcftools 取 DRAGEN gVCF 位點")
        tmp_c = out / "B.dragen.expanded.vcf.gz"
        r.run("bcftools_1.23.1.sif", ["bcftools", "convert", "--gvcf2vcf", "-f", str(paths["fasta"]),
                                      "-Oz", "-o", str(tmp_c), str(tmp_b)], label="bcftools 展開 gVCF block")
        r.run("bcftools_1.23.1.sif", ["bcftools", "view", "-T", str(regions), "-Ov", "-o", str(bsub),
                                      str(tmp_c)], label="bcftools 只留 PharmCAT 位點")
    sample_b = None
    with open(bsub) as fh:
        for line in fh:
            if line.startswith("#CHROM"):
                sample_b = line.rstrip("\n").split("\t")[9]
                break

    variants = {}  # label -> (vcf, sample)
    changes = {}

    def bgzip(plain):
        gz = Path(str(plain) + ".gz")
        r.run("bcftools_1.23.1.sif", ["bcftools", "view", "-Oz", "-o", str(gz), str(plain)], label=f"bgzip {plain.name}")
        r.run("bcftools_1.23.1.sif", ["bcftools", "index", "-t", "-f", str(gz)], label=f"index {gz.name}")
        return gz

    mnps = {}
    for suffix, hc in hcs.items():
        a0 = out / f"A0{suffix}.vcf"
        transform_vcf(hc, a0, mode="ref", rule="none")
        variants[f"A0{suffix}"] = (bgzip(a0), sid)
        mnps[f"A{suffix or '.m1'}"] = mnp_records(hc)
        for m in modes:
            a = out / f"A_{m}{suffix}.vcf"
            changes[f"A_{m}{suffix}"] = transform_vcf(hc, a, mode=m, rule="quality",
                                                      min_gq=args.min_gq, min_dp=args.min_dp)
            variants[f"A_{m}{suffix}"] = (bgzip(a), sid)
    for m in modes:
        b = out / f"B_{m}.vcf"
        changes[f"B_{m}"] = transform_vcf(bsub, b, mode=m, rule="filter", trim=True)
        variants[f"B_{m}"] = (bgzip(b), sample_b)

    results = {"orig": pharmcat_genes(paths["report"]) if paths["report"].is_file() else {}}
    for label, (vcf, sample) in variants.items():
        results[label] = pharmcat_genes(run_pharmcat(r, vcf, sample, paths["outside"], out / f"pharmcat_{label}", label))
    tsv = pgx_tsv_genes(paths["pgx_tsv"])
    if "MT-RNR1" in tsv:
        results["orig"]["MT-RNR1"] = tsv["MT-RNR1"]
    results["C_dragen"] = dragen_genes(paths["targeted"])

    canon, rule_name = comparer()
    cols = list(results)
    rows = []
    for g in GENES:
        labels = {c: (results[c].get(g) or {}).get("labels") or [] for c in cols}
        row = {"gene": g, "source": OUTSIDE.get(g, "PharmCAT VCF" if g != "MT-RNR1" else "pgx.tsv / DRAGEN")}
        for c in cols:
            row[c] = "; ".join(labels[c]) or "—"
        for c in cols:
            if c != "C_dragen":
                s = same(canon, g, labels[c], labels["C_dragen"])
                row[f"{c}=C"] = "" if s is None else ("=" if s else "≠")
        rows.append(row)

    header = ["gene", "source", *cols, *[f"{c}=C" for c in cols if c != "C_dragen"]]
    with open(out / "summary.tsv", "w") as fh:
        fh.write("\t".join(header) + "\n")
        for row in rows:
            fh.write("\t".join(str(row.get(h, "")) for h in header) + "\n")

    print()
    print(f"===== {sid}：各方法結果（比對規則：{rule_name}；≠ 表示與 DRAGEN targeted.json 不同）=====")
    print(f"A0 = 照 pipeline 重跑 HaplotypeCaller；A = 再加 GQ>={args.min_gq}、DP>={args.min_dp}；"
          f"B = DRAGEN gVCF，FILTER 不是 PASS 的非 ref 呼叫；_ref 當 0/0（同 DRAGEN），_nocall 當 ./.")
    print("沒有 .m0 = --max-mnp-distance 1（同 pipeline）；.m0 = --max-mnp-distance 0（相鄰 SNP 不合併）")
    width = 14
    cut = lambda v: v if len(v) <= width else v[:width - 1] + "…"
    print(f"{'gene':8s} {'來源':12s} " + " ".join(f"{c:{width}s}" for c in cols) + "  ≠DRAGEN")
    for row in rows:
        diff = [k[:-2] for k in row if k.endswith("=C") and row[k] == "≠"]
        print(f"{row['gene']:8s} {row['source'][:12]:12s} " + " ".join(f"{cut(row[c]):{width}s}" for c in cols)
              + "  " + ",".join(diff))
    print("（完整文字見 summary.tsv）")
    print()
    for label, items in changes.items():
        print(f"===== {label}：被過濾改寫的呼叫 {len(items)} 個 =====")
        for x in items:
            print(f"  {x['chrom']}:{x['pos']} {x['ref']}>{x['alt']} GT={x['gt']} GQ={x['gq']} DP={x['dp']}"
                  f" AD={x['ad']} VAF={x['vaf']} FILTER={x['filter']} -> {x['new_gt']}")
    print()
    for label, items in mnps.items():
        print(f"===== {label}：HaplotypeCaller 合併成 MNP 的紀錄 {len(items)} 個（PharmCAT 位點是逐一 SNP）=====")
        for x in items:
            print(f"  {x}")
    print()
    diff_genes = [row["gene"] for row in rows if any(v == "≠" for k, v in row.items() if k.endswith("=C"))]
    for g in diff_genes:
        print(f"===== {g}：各方法的非 ref 呼叫 / DRAGEN missingVariantSites =====")
        for c in cols:
            calls = (results[c].get(g) or {}).get("calls") or []
            print(f"  {c:10s} " + (" | ".join(calls) if calls else "—"))
    print()
    print(f"輸出在 {out}（summary.tsv、各方法 PharmCAT report、tools.log）")
    return 0


if __name__ == "__main__":
    sys.exit(main())
