#!/usr/bin/env python3
"""Collect CYP2D6 evidence for cases where DRAGEN and in-house (StellarPGx)
give different phenotypes.  Research use, read-only.

For each sample it prints, from the DRAGEN BAM / VCF and the in-house outputs:

* the DRAGEN genotype (targeted.json) and the StellarPGx output (07_pgx
  {ID}.stellarpgx.tsv, published and/or batch re-run);
* read depth over CYP2D6 exons 1-8 and exon 9 relative to a flanking
  baseline, at MAPQ>=0 and MAPQ>=20.  Copy number ~= 2 * depth / baseline.
  *36 (and *36-like hybrids) carry a CYP2D7-derived exon 9, so reads from
  those copies map away from CYP2D6 exon 9: the exon 1-8 copy number minus the
  exon 9 copy number estimates the number of *36-type copies;
* base counts in the BAM and the DRAGEN / in-house VCF calls at the key
  CYP2D6 sites (rs28371725 *41, rs16947 *2, rs1065852 *10, rs5030865 *14,
  rs1135822 *49, rs1135840, rs118203758 *71, rs532668079 *75, rs769258 *35,
  rs773790593 *87; definitions from PharmCAT 3.2.0 CYP2D6_translation.json);
* per-exon copy number at MAPQ>=0 (approximate exon boundaries), for
  CYP2D7-2D6 hybrids such as *13 and *68.

Run on the server (repo directory):

    git fetch -q origin claude/plan-ngs-ui-RQW8J && \
    git show FETCH_HEAD:scripts/pgx_compare/cyp2d6_evidence.py > /tmp/cyp2d6_evidence.py && \
    python3 /tmp/cyp2d6_evidence.py --default-set    # 45 cases + 8 controls
    python3 /tmp/cyp2d6_evidence.py --round2         # 19 undecided + 8 controls

Writes --out (default /tmp/cyp2d6_evidence_<time>/) with evidence.tsv and
evidence.txt; the terminal shows the same text.
"""
from __future__ import annotations

import argparse
import glob
import os
import shutil
import statistics
import subprocess
import sys
import time

# 45 cases with different phenotypes (m0_flt vs DRAGEN, 2026-12-12)
DIFF_45 = """
26T01054 26T01137 26T01160 26T01240 26T01468 26T01588 26T01596
26T00088 26T00285 26T00448 26T00590 26T00633 26T00903 26T00950 26T01167
26T01195 26T01206 26T01302 26T01362 26T01449 26T01561 26T01592 26T01615
26T01690 26T01760
26T00024 26T00062 26T00106 26T00150 26T00488 26T00575 26T00591 26T00688
26T00689 26T00703 26T00754 26T00757 26T00765 26T00841 26T01217 26T01262
26T01304 26T01356 26T01500 26T01535
""".split()
# concordant controls: CN2 (*1/*1, *10/*10), CN1 (*1/*5, *10/*5),
# *36 tandem (*10+*36/*10+*36, *1/*10+*36), duplication (*1/*1x2), *41
CONTROLS = """
26T00016 26T00108 26T00039 26T00009 26T00003 26T00005 26T00700 26T00195
""".split()

# second round (2026-12-12): undecided or hybrid-containing cases
ROUND2 = """
26T00024 26T00703 26T01304 26T01262 26T00765 26T00106 26T00689 26T00754
26T01206 26T01760 26T00841 26T01217 26T01356 26T00062 26T01535 26T01500
26T00591 26T00950 26T01195
""".split()

CHR = "chr22"
REGIONS = {
    "base": (41_800_000, 42_100_000),   # flanking baseline (median depth)
    "d6_ex1_8": (42_127_450, 42_130_800),
    "d6_ex9": (42_126_560, 42_126_760),
}
SITES = [
    ("rs28371725", 42127803, "C", "T", "*41"),
    ("rs16947", 42127941, "G", "A", "*2"),
    ("rs1065852", 42130692, "G", "A", "*10"),
    ("rs5030865", 42129033, "C", "T", "*14"),
    ("rs1135822", 42129180, "A", "T", "*49"),
    ("rs1135840", 42126611, "C", "G", "ex9"),
    ("rs118203758", 42130667, "C", "T", "*71"),
    ("rs532668079", 42126746, "C", "T", "*75"),
    ("rs769258", 42130761, "C", "T", "*35"),
    ("rs773790593", 42130778, "G", "A", "*87"),
]
# approximate CYP2D6 exons (hg38, minus strand), for hybrid (*13, *68) checks
EXONS = [
    ("ex1", (42_130_610, 42_130_810)), ("ex2", (42_129_735, 42_129_910)),
    ("ex3", (42_129_030, 42_129_190)), ("ex4", (42_128_780, 42_128_945)),
    ("ex5", (42_128_170, 42_128_355)), ("ex6", (42_127_840, 42_127_985)),
    ("ex7", (42_127_445, 42_127_635)), ("ex8", (42_126_870, 42_126_985)),
    ("ex9", (42_126_560, 42_126_760)),
]
RAW_ROOTS = ["/datalake_Raw/datalake_Raw/Novaseq", "/home/datalake_Raw/Novaseq"]
TERTIARY_ROOTS = ["/datalake_Intermediate/pipeline/tertiary_output",
                  "/home/datalake_Intermediate/pipeline/tertiary_output"]
BATCH = "/datalake_Intermediate/n102968/pgx_batch_26T"
CONTAINER_DIRS = ["/datalake_Intermediate/pipeline/nextflow_containers",
                  "/home/pipeline/reference/hg38/ngs_ui/containers",
                  "/home/datalake_Intermediate/pipeline/nextflow_containers",
                  "/home/pipeline/nextflow_containers"]
BINDS = "/datalake_Raw,/datalake_Intermediate"


def tool(name: str, sif_pattern: str) -> list[str] | None:
    path = shutil.which(name)
    if path:
        return [path]
    for d in CONTAINER_DIRS:
        hits = sorted(glob.glob(os.path.join(d, sif_pattern)))
        if hits:
            return ["apptainer", "exec", "-B", BINDS, hits[-1], name]
    return None


def run(cmd: list[str]) -> str:
    try:
        return subprocess.run(cmd, check=False, capture_output=True, text=True).stdout
    except OSError as exc:  # pragma: no cover - server only
        return f"ERROR {exc}"


def mean_median(values: list[int]) -> tuple[float, float]:
    if not values:
        return 0.0, 0.0
    return sum(values) / len(values), float(statistics.median(values))


def depth(samtools: list[str], bam: str, region: tuple[int, int], mapq: int) -> list[int]:
    out = run(samtools + ["depth", "-a", "-Q", str(mapq), "-r",
                          f"{CHR}:{region[0]}-{region[1]}", bam])
    vals = []
    for line in out.splitlines():
        parts = line.split("\t")
        if len(parts) >= 3 and parts[2].isdigit():
            vals.append(int(parts[2]))
    return vals


def count_bases(pileup: str) -> dict[str, int]:
    """Count A/C/G/T in a samtools mpileup base string (no reference)."""
    counts = {b: 0 for b in "ACGT"}
    i = 0
    while i < len(pileup):
        ch = pileup[i]
        if ch == "^":
            i += 2
            continue
        if ch in "+-":
            j = i + 1
            num = ""
            while j < len(pileup) and pileup[j].isdigit():
                num += pileup[j]
                j += 1
            i = j + int(num or 0)
            continue
        up = ch.upper()
        if up in counts:
            counts[up] += 1
        i += 1
    return counts


def pileup_counts(samtools: list[str], bam: str, pos: int, mapq: int) -> dict[str, int]:
    out = run(samtools + ["mpileup", "-B", "-Q", "0", "-q", str(mapq), "-d", "100000",
                          "-r", f"{CHR}:{pos}-{pos}", bam])
    for line in out.splitlines():
        parts = line.split("\t")
        if len(parts) >= 5 and parts[1] == str(pos):
            return count_bases(parts[4])
    return {b: 0 for b in "ACGT"}


def vcf_calls(bcftools: list[str] | None, vcf: str, indexed: bool) -> dict[int, str]:
    if not bcftools or not vcf or not os.path.exists(vcf):
        return {}
    regions = ",".join(f"{CHR}:{p}" for _, p, *_ in SITES)
    flag = "-r" if indexed else "-t"
    out = run(bcftools + ["query", flag, regions,
                          "-f", "%POS\t%REF\t%ALT\t%FILTER[\t%GT\t%AD]\n", vcf])
    res = {}
    for line in out.splitlines():
        p = line.split("\t")
        if len(p) >= 6 and p[0].isdigit():
            res[int(p[0])] = f"{p[1]}>{p[2]} {p[4]} AD={p[5]} {p[3]}"
    return res


def latest(paths: list[str]) -> str:
    return sorted(paths)[-1] if paths else ""


def find_sample(sid: str) -> dict[str, str]:
    vcfs = []
    for root in RAW_ROOTS:
        vcfs += glob.glob(f"{root}/*/vcf.gz/{sid}.hard-filtered.vcf.gz")
        if vcfs:
            break
    vcf = latest(vcfs)
    run_dir = os.path.dirname(os.path.dirname(vcf)) if vcf else ""
    info = {"vcf": vcf, "run": run_dir,
            "bam": f"{run_dir}/bam/{sid}.bam" if run_dir else ""}
    tj = [f"{run_dir}/other/{sid}/germline_seq/{sid}.targeted.json",
          f"{run_dir}/vcf.gz/{sid}.targeted.json"] if run_dir else []
    info["targeted"] = next((p for p in tj if os.path.exists(p)), "")
    stellar = []
    for root in TERTIARY_ROOTS:
        stellar += glob.glob(f"{root}/{sid}*/07_pgx/*.stellarpgx.tsv")
    stellar += glob.glob(f"{BATCH}/results/m0_flt/{sid}/07_pgx/*.stellarpgx.tsv")
    info["stellar"] = stellar
    info["inhouse_vcf"] = latest(glob.glob(f"{BATCH}/results/m0_flt/{sid}/pgx_gvcf/{sid}.pharmcat.vcf.gz"))
    return info


def dragen_cyp2d6(path: str) -> str:
    if not path:
        return ""
    import json
    try:
        d = json.load(open(path))
    except (OSError, ValueError):
        return ""
    c = d.get("cyp2d6") or {}
    return f"{c.get('genotype')} ({c.get('genotypeFilter')})"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("samples", nargs="*")
    ap.add_argument("--default-set", action="store_true",
                    help="45 discordant cases + 8 concordant controls")
    ap.add_argument("--round2", action="store_true",
                    help="19 undecided / hybrid cases + 8 controls, with per-exon depth")
    ap.add_argument("--out")
    args = ap.parse_args()
    samples = list(args.samples)
    if args.default_set:
        samples += CONTROLS + DIFF_45
    if args.round2:
        samples += CONTROLS + ROUND2
    if not samples:
        ap.error("give sample IDs or --default-set")
    samtools = tool("samtools", "*samtools*.sif")
    bcftools = tool("bcftools", "bcftools*.sif")
    if not samtools:
        print("找不到 samtools（PATH 或容器目錄）", file=sys.stderr)
        return 1
    out_dir = args.out or time.strftime("/tmp/cyp2d6_evidence_%Y%m%d_%H%M%S")
    os.makedirs(out_dir, exist_ok=True)
    tsv = open(os.path.join(out_dir, "evidence.tsv"), "w")
    txt = open(os.path.join(out_dir, "evidence.txt"), "w")

    def say(s: str = "") -> None:
        print(s, flush=True)
        txt.write(s + "\n")

    say(f"samtools: {' '.join(samtools)}")
    say(f"bcftools: {' '.join(bcftools) if bcftools else '-'}")
    head = ["sample", "group", "dragen", "base_median_q20",
            "cn_ex1_8_q0", "cn_ex1_8_q20", "cn_ex9_q0", "cn_ex9_q20"]
    head += [f"{rs}_bam_q0" for rs, *_ in SITES]
    head += [f"{rs}_dragen" for rs, *_ in SITES] + [f"{rs}_inhouse" for rs, *_ in SITES]
    head += [f"cn_{name}_q0" for name, _ in EXONS]
    head += ["stellarpgx"]
    tsv.write("\t".join(head) + "\n")
    for sid in samples:
        group = "control" if sid in CONTROLS and sid not in DIFF_45 else "diff"
        info = find_sample(sid)
        say(f"===== {sid} ({group})")
        if not info["bam"] or not os.path.exists(info["bam"]):
            say(f"  找不到 DRAGEN BAM（run={info['run'] or '-'}）")
            continue
        say(f"  run: {info['run']}")
        dg = dragen_cyp2d6(info["targeted"])
        say(f"  DRAGEN cyp2d6: {dg}")
        _, base = mean_median(depth(samtools, info["bam"], REGIONS["base"], 20))
        cn = {}
        for key in ("d6_ex1_8", "d6_ex9"):
            for q in (0, 20):
                m, _ = mean_median(depth(samtools, info["bam"], REGIONS[key], q))
                cn[(key, q)] = 2 * m / base if base else 0.0
        say(f"  baseline median depth (MAPQ>=20): {base:.1f}")
        say("  CN exons1-8 q0/q20: %.2f / %.2f   CN exon9 q0/q20: %.2f / %.2f"
            % (cn[("d6_ex1_8", 0)], cn[("d6_ex1_8", 20)], cn[("d6_ex9", 0)], cn[("d6_ex9", 20)]))
        exon_cn = []
        for name, region in EXONS:
            m, _ = mean_median(depth(samtools, info["bam"], region, 0))
            exon_cn.append(2 * m / base if base else 0.0)
        say("  per-exon CN q0: " + " ".join(
            f"{name} {v:.2f}" for (name, _), v in zip(EXONS, exon_cn)))
        dv = vcf_calls(bcftools, info["vcf"], True)
        iv = vcf_calls(bcftools, info["inhouse_vcf"], False)
        row = [sid, group, dg, f"{base:.1f}"] + [
            f"{cn[(k, q)]:.2f}" for k, q in
            (("d6_ex1_8", 0), ("d6_ex1_8", 20), ("d6_ex9", 0), ("d6_ex9", 20))]
        bam_cells = []
        for rs, pos, ref, alt, label in SITES:
            c = pileup_counts(samtools, info["bam"], pos, 0)
            frac = c[alt] / max(1, c[ref] + c[alt])
            cell = f"{ref}{c[ref]}/{alt}{c[alt]} ({frac:.2f})"
            bam_cells.append(cell)
            say(f"  {rs:<11} {label:<4} BAM {cell:<22} DRAGEN {dv.get(pos, '-'):<28} in-house {iv.get(pos, '-')}")
        row += bam_cells
        row += [dv.get(p, "") for _, p, *_ in SITES] + [iv.get(p, "") for _, p, *_ in SITES]
        row += [f"{v:.2f}" for v in exon_cn]
        stellar_txt = []
        for path in info["stellar"]:
            say(f"  StellarPGx {path}")
            try:
                content = open(path).read().strip()
            except OSError:
                content = ""
            for line in content.splitlines()[:20]:
                say(f"    {line}")
            stellar_txt.append(content.replace("\t", " ").replace("\n", " | "))
        if not info["stellar"]:
            say("  StellarPGx: 找不到 stellarpgx.tsv")
        row.append(" || ".join(stellar_txt))
        tsv.write("\t".join(row) + "\n")
        tsv.flush()
    tsv.close()
    txt.close()
    print(f"\n輸出：{out_dir}/evidence.tsv、evidence.txt")
    return 0


if __name__ == "__main__":
    sys.exit(main())
