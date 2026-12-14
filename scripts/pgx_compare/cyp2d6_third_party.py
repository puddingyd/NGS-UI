#!/usr/bin/env python3
"""Run Cyrius, Aldy and PyPGx on CYP2D6 for the discordant cases.

Research use (2026-12-13).  For the 45 cases where DRAGEN and in-house
(StellarPGx) give different CYP2D6 phenotypes, plus 8 concordant controls,
run three other CYP2D6 callers on the same DRAGEN BAMs and compare:

  Cyrius 1.1.1  (Illumina; DRAGEN's CYP2D6 caller is derived from it, so it is
                 not fully independent of DRAGEN)
  Aldy 4.8.3    (combinatorial optimisation, ortools CBC solver)
  PyPGx 0.28.0  (pypgx-bundle 0.28.0; Beagle phasing needs java)

Step 1, install once (needs pip / GitHub access; ~1 GB):

    python3 cyp2d6_third_party.py --setup [--tools-dir DIR] [--python /path/python3]

Step 2, run (repo directory, no git pull needed):

    git fetch -q origin claude/plan-ngs-ui-RQW8J && rm -rf /tmp/cyp2d6v && mkdir -p /tmp/cyp2d6v && \\
    git archive FETCH_HEAD scripts/pgx_compare backend/app/services/cyp2d6_evidence.py \\
      backend/app/services/cyp2d6_definitions.json | tar -x -C /tmp/cyp2d6v && \\
    python3 /tmp/cyp2d6v/scripts/pgx_compare/cyp2d6_third_party.py --setup && \\
    python3 /tmp/cyp2d6v/scripts/pgx_compare/cyp2d6_third_party.py --jobs 8

Output --out (default <batch>/cyp2d6_third_party): compare.tsv (one row per
sample: DRAGEN, in-house, each tool, activity/phenotype, the hand verdict),
summary.tsv, logs/ (each tool's full output).  Each tool is optional: if one
fails the others still run, and the failure is in logs/ and the terminal.
"""
from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import os
import re
import shutil
import subprocess
import sys
import time
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import cyp2d6_evidence as ev  # noqa: E402
from cyp2d6_verify_batch import MANUAL, load_rules, read_recall  # noqa: E402

VERSIONS = {"cyrius": "1.1.1", "aldy": "4.8.3", "pypgx": "0.28.0"}
BUNDLE_URL = "https://github.com/sbslee/pypgx-bundle"
DEFAULT_TOOLS = "/datalake_Intermediate/n102968/cyp2d6_tools"
FASTA_CANDIDATES = [
    "/datalake_Intermediate/pipeline/reference/hg38/Homo_sapiens_assembly38.fasta",
    "/home/pipeline/reference/hg38/Homo_sapiens_assembly38.fasta",
    "/home/datalake_Intermediate/pipeline/reference/hg38/Homo_sapiens_assembly38.fasta",
]
TOOLS = ("cyrius", "aldy", "pypgx")


def sh(cmd: list[str], log: Path, env: dict | None = None, cwd: str | None = None) -> int:
    log.parent.mkdir(parents=True, exist_ok=True)
    with open(log, "a") as fh:
        fh.write(f"\n$ {' '.join(cmd)}\n")
        fh.flush()
        try:
            return subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT,
                                  env=env, cwd=cwd, check=False).returncode
        except OSError as exc:
            fh.write(f"ERROR {exc}\n")
            return 127


def setup(tools_dir: Path, python: str) -> int:
    venv = tools_dir / "venv"
    log = tools_dir / "setup.log"
    tools_dir.mkdir(parents=True, exist_ok=True)
    if not (venv / "bin" / "python").exists():
        print(f"[setup] 建立 venv：{venv}（{python}）")
        if sh([python, "-m", "venv", str(venv)], log):
            print(f"建立 venv 失敗，見 {log}")
            return 1
    pip = [str(venv / "bin" / "python"), "-m", "pip"]
    sh(pip + ["install", "-q", "--upgrade", "pip"], log)
    pkgs = [f"{k}=={v}" for k, v in VERSIONS.items()]
    print(f"[setup] pip install {' '.join(pkgs)}")
    if sh(pip + ["install", "-q"] + pkgs, log):
        print(f"pip install 失敗，見 {log}")
        return 1
    bundle = tools_dir / "pypgx-bundle"
    if not bundle.exists():
        print(f"[setup] 下載 pypgx-bundle {VERSIONS['pypgx']}")
        if sh(["git", "clone", "--branch", VERSIONS["pypgx"], "--depth", "1", BUNDLE_URL, str(bundle)], log):
            print(f"pypgx-bundle 下載失敗，見 {log}")
            return 1
    for exe in ("cyrius", "aldy", "pypgx"):
        ok = (venv / "bin" / exe).exists()
        print(f"[setup] {exe}: {'OK' if ok else '找不到'}")
    java = shutil.which("java")
    print(f"[setup] java: {java or '找不到（PyPGx 需要，可用 --java-home 指定）'}")
    print(f"[setup] 完成，見 {log}")
    return 0


# ------------------------------------------------------------------ parsing

def parse_cyrius(tsv: Path) -> dict[str, str]:
    out = {}
    if not tsv.exists():
        return out
    with open(tsv) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            gt = r.get("Genotype") or ""
            flt = r.get("Filter") or ""
            out[r.get("Sample", "")] = gt if flt in ("PASS", "") else f"{gt} ({flt})"
    return out


def parse_aldy(path: Path) -> str:
    """Major diplotype(s) of every optimal solution, ';'-joined."""
    sols = {}
    if not path.exists():
        return ""
    for line in path.read_text().splitlines():
        if not line or line.startswith("#"):
            continue
        f = line.split("\t")
        if len(f) > 3 and f[2] not in sols:
            sols[f[2]] = f[3]
    return ";".join(dict.fromkeys(sols.values()))


def parse_pypgx(text: str) -> dict[str, tuple[str, str]]:
    out = {}
    lines = [l for l in text.splitlines() if l.strip()]
    if not lines:
        return out
    head = lines[0].split("\t")
    for line in lines[1:]:
        f = line.split("\t")
        row = dict(zip(head, f))
        sid = f[0]
        out[sid] = (row.get("Genotype", ""), row.get("Phenotype", ""))
    return out


def clean(text: str) -> str:
    """Tool output -> diplotype text the rule parser reads."""
    t = (text or "").strip()
    t = re.sub(r"\s*\(.*?\)\s*$", "", t)
    t = t.replace(" ", "")
    t = re.sub(r"(\*\d+)\.\d+", r"\1", t)        # Aldy / PyPGx sub-alleles
    return t


# ------------------------------------------------------------------ runners

def run_cyrius(venv: Path, samples: dict[str, str], out: Path, threads: int) -> dict[str, str]:
    d = out / "cyrius"
    d.mkdir(parents=True, exist_ok=True)
    manifest = d / "manifest.txt"
    manifest.write_text("".join(f"{b}\n" for b in samples.values()))
    log = out / "logs" / "cyrius.log"
    rc = sh([str(venv / "bin" / "cyrius"), "-m", str(manifest), "-g", "38", "-o", str(d),
             "-p", "cyrius", "-t", str(threads)], log)
    res = parse_cyrius(d / "cyrius.tsv")
    by_bam = {Path(b).name.replace(".bam", ""): s for s, b in samples.items()}
    mapped = {by_bam.get(k, k): v for k, v in res.items()}
    print(f"[cyrius] exit {rc}，{len(mapped)}/{len(samples)} 例有結果")
    return mapped


def run_aldy(venv: Path, samples: dict[str, str], out: Path, jobs: int) -> dict[str, str]:
    d = out / "aldy"
    d.mkdir(parents=True, exist_ok=True)

    def one(item):
        sid, bam = item
        res = d / f"{sid}.aldy"
        if not res.exists() or res.stat().st_size == 0:
            sh([str(venv / "bin" / "aldy"), "genotype", "-p", "illumina", "-g", "CYP2D6",
                "--genome", "hg38", "-o", str(res), bam], out / "logs" / "aldy" / f"{sid}.log")
        return sid, parse_aldy(res)

    with ThreadPoolExecutor(max_workers=max(1, jobs)) as pool:
        res = dict(pool.map(one, samples.items()))
    print(f"[aldy] {sum(1 for v in res.values() if v)}/{len(samples)} 例有結果")
    return res


def run_pypgx(venv: Path, samples: dict[str, str], out: Path, fasta: str,
              bundle: Path, env: dict) -> dict[str, tuple[str, str]]:
    d = out / "pypgx"
    d.mkdir(parents=True, exist_ok=True)
    log = out / "logs" / "pypgx.log"
    exe = str(venv / "bin" / "pypgx")
    env = dict(env, PYPGX_BUNDLE=str(bundle))
    bams = d / "bams.txt"
    bams.write_text("".join(f"{b}\n" for b in samples.values()))
    steps = [
        ("variants.vcf.gz", [exe, "create-input-vcf", str(d / "variants.vcf.gz"), fasta, str(bams),
                             "--genes", "CYP2D6", "--assembly", "GRCh38"]),
        ("depth.zip", [exe, "prepare-depth-of-coverage", str(d / "depth.zip"), str(bams),
                       "--genes", "CYP2D6", "--assembly", "GRCh38"]),
        ("control.zip", [exe, "compute-control-statistics", "VDR", str(d / "control.zip"),
                         str(bams), "--assembly", "GRCh38"]),
    ]
    for name, cmd in steps:
        if not (d / name).exists():
            print(f"[pypgx] {cmd[1]}")
            if sh(cmd, log, env=env):
                print(f"[pypgx] {cmd[1]} 失敗，見 {log}")
                return {}
    run_dir = d / "run"
    if not (run_dir / "results.zip").exists():
        print("[pypgx] run-ngs-pipeline")
        if run_dir.exists():
            shutil.rmtree(run_dir)
        if sh([exe, "run-ngs-pipeline", "CYP2D6", str(run_dir), "--variants", str(d / "variants.vcf.gz"),
               "--depth-of-coverage", str(d / "depth.zip"), "--control-statistics", str(d / "control.zip"),
               "--assembly", "GRCh38"], log, env=env):
            print(f"[pypgx] run-ngs-pipeline 失敗，見 {log}")
            return {}
    text = subprocess.run([exe, "print-data", str(run_dir / "results.zip")], env=env,
                          capture_output=True, text=True, check=False).stdout
    (d / "results.tsv").write_text(text)
    res = parse_pypgx(text)
    by_bam = {Path(b).name.replace(".bam", ""): s for s, b in samples.items()}
    mapped = {by_bam.get(k, k): v for k, v in res.items()}
    print(f"[pypgx] {len(mapped)}/{len(samples)} 例有結果")
    return mapped


# ------------------------------------------------------------------ main

def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--setup", action="store_true", help="install the three tools and exit")
    ap.add_argument("--tools-dir", default=DEFAULT_TOOLS)
    ap.add_argument("--python", default=sys.executable, help="python used to build the venv")
    ap.add_argument("--java-home", help="directory containing bin/java (PyPGx Beagle)")
    ap.add_argument("--fasta", help="GRCh38 FASTA (PyPGx); default: auto-detect")
    ap.add_argument("--per-gene", default=f"{ev.BATCH}/report/per_gene.tsv")
    ap.add_argument("--column", default="m0_flt")
    ap.add_argument("--recall", default=os.path.expanduser("~/pgx_recall_26T.tsv"))
    ap.add_argument("--rules", help="path of backend cyp2d6_evidence.py")
    ap.add_argument("--out", default=f"{ev.BATCH}/cyp2d6_third_party")
    ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument("--tools", default=",".join(TOOLS), help="subset, e.g. cyrius,aldy")
    ap.add_argument("--sample", nargs="*", help="default: 45 discordant + 8 controls")
    args = ap.parse_args()

    tools_dir = Path(args.tools_dir)
    if args.setup:
        return setup(tools_dir, args.python)
    venv = tools_dir / "venv"
    if not (venv / "bin" / "python").exists():
        print(f"找不到 {venv}，請先執行 --setup", file=sys.stderr)
        return 1
    rules = load_rules(args.rules)
    out = Path(args.out)
    (out / "logs").mkdir(parents=True, exist_ok=True)
    env = dict(os.environ)
    env["PATH"] = f"{venv / 'bin'}:{env.get('PATH', '')}"
    if args.java_home:
        env["PATH"] = f"{args.java_home}/bin:{env['PATH']}"
    os.environ["PATH"] = env["PATH"]

    wanted = args.sample or (ev.CONTROLS + ev.DIFF_45)
    calls = {}
    if os.path.exists(args.per_gene):
        with open(args.per_gene, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r.get("gene") == "CYP2D6":
                    calls[r["sample"]] = (r.get("dragen", ""), r.get(args.column, ""))
    recall = read_recall(args.recall)
    samples = {}
    for sid in dict.fromkeys(wanted):
        bam = recall.get(sid) or ev.find_sample(sid)["bam"]
        if bam and os.path.exists(bam):
            samples[sid] = bam
        else:
            print(f"[skip] {sid} 找不到 BAM")
    print(f"[cyp2d6] {len(samples)} 例；輸出 {out}")

    use = set(args.tools.split(","))
    res = {t: {} for t in TOOLS}
    t0 = time.time()
    if "cyrius" in use:
        res["cyrius"] = run_cyrius(venv, samples, out, args.jobs)
    if "aldy" in use:
        res["aldy"] = run_aldy(venv, samples, out, args.jobs)
    if "pypgx" in use:
        fasta = args.fasta or next((p for p in FASTA_CANDIDATES if os.path.exists(p)), "")
        java = shutil.which("java", path=env["PATH"])
        bundle = tools_dir / "pypgx-bundle"
        if not fasta:
            print("[pypgx] 找不到 GRCh38 FASTA，請用 --fasta 指定；略過")
        elif not java:
            print("[pypgx] 找不到 java，請用 --java-home 指定；略過")
        elif not bundle.exists():
            print(f"[pypgx] 找不到 {bundle}，請先 --setup；略過")
        else:
            res["pypgx"] = {k: v[0] for k, v in run_pypgx(venv, samples, out, fasta, bundle, env).items()}

    fields = ["sample", "group", "manual", "dragen", "inhouse"]
    for t in TOOLS:
        fields += [t, f"{t}_phenotype", f"{t}_vs_dragen", f"{t}_vs_inhouse"]
    fields += ["dragen_phenotype", "inhouse_phenotype"]
    rows, tally = [], Counter()

    def sig(text):
        try:
            opts = rules.parse_options(clean(text))
        except rules.ParseError:
            return None
        return {rules.signature(o) for o in opts}

    def same(a, b):
        sa, sb = sig(a), sig(b)
        return bool(sa and sb and sa & sb)

    for sid in samples:
        d, h = calls.get(sid, ("", ""))
        row = {"sample": sid, "group": "control" if sid in ev.CONTROLS else "diff",
               "manual": MANUAL.get(sid, ""), "dragen": d, "inhouse": h,
               "dragen_phenotype": rules.phenotype(rules.activity(d)),
               "inhouse_phenotype": rules.phenotype(rules.activity(h))}
        for t in TOOLS:
            raw = res[t].get(sid, "")
            row[t] = raw
            if not raw:
                continue
            ph = rules.phenotype(rules.activity(clean(raw)))
            row[f"{t}_phenotype"] = ph
            vd, vh = same(raw, d), same(raw, h)
            row[f"{t}_vs_dragen"] = "同" if vd else ""
            row[f"{t}_vs_inhouse"] = "同" if vh else ""
            if row["group"] == "diff":
                pd_, ph_ = row["dragen_phenotype"], row["inhouse_phenotype"]
                key = ("DRAGEN" if vd else "in-house" if vh else
                       "表型同 DRAGEN" if ph == pd_ else "表型同 in-house" if ph == ph_ else "都不同")
                tally[(t, key)] += 1
                tally[(t, row["manual"], key)] += 1
        rows.append(row)

    with open(out / "compare.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    with open(out / "summary.tsv", "w") as fh:
        fh.write("tool\tmanual\tagrees_with\tn\n")
        for k, n in sorted(tally.items()):
            if len(k) == 3:
                fh.write(f"{k[0]}\t{k[1]}\t{k[2]}\t{n}\n")
    (out / "summary.json").write_text(json.dumps(
        {"versions": VERSIONS, "n": len(rows),
         "by_tool": {f"{k[0]}|{k[1]}": n for k, n in tally.items() if len(k) == 2},
         "by_manual": {f"{k[0]}|{k[1]}|{k[2]}": n for k, n in tally.items() if len(k) == 3}},
        ensure_ascii=False, indent=1))

    print("\n45 例各工具與兩邊的關係（diplotype 相同，否則看表型）：")
    for t in TOOLS:
        parts = [f"{k[1]} {n}" for k, n in sorted(tally.items()) if len(k) == 2 and k[0] == t]
        if parts:
            print(f"  {t}：" + "、".join(parts))
    ctrl = [r for r in rows if r["group"] == "control"]
    for t in TOOLS:
        ok = sum(1 for r in ctrl if r.get(f"{t}_vs_dragen"))
        if any(r.get(t) for r in ctrl):
            print(f"  對照 {len(ctrl)} 例 {t} 與 DRAGEN 相同：{ok}")
    print(f"\n完成，{time.time() - t0:.0f} 秒；結果在 {out}（compare.tsv、summary.tsv、logs/）")
    return 0


if __name__ == "__main__":
    sys.exit(main())
