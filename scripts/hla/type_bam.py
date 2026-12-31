#!/usr/bin/env python3
"""Trial run: HLA typing of cases or BAMs with the same steps as the HLA card,
printed as a table.  Reads BAMs; writes only below --out, never into a case.

  "$NGS_UI_VENV_PYTHON" scripts/hla/type_bam.py --sample 26WE0110-nckuh 26G00203-dragen
  "$NGS_UI_VENV_PYTHON" scripts/hla/type_bam.py --bam /path/VAL-45.bam --wgs --truth HG001

A finished BAM is not run again (--force does).  --truth HG001 compares with
published NA12878 types.  Samples that share a person can be given together:
the last table puts every sample side by side.
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
import tempfile
import time
import shutil
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "backend"))
from app import config  # noqa: E402
from app.services import hla  # noqa: E402

# NA12878 G groups in the HLA*LA repository (NA12878_example_output_G.txt),
# first two fields; DPA1/DPB1 are not listed there.
TRUTH = {"HG001": {"HLA-A": ("A*01:01", "A*11:01"), "HLA-B": ("B*08:01", "B*56:01"),
                   "HLA-C": ("C*01:02", "C*07:01"), "HLA-DRB1": ("DRB1*01:01", "DRB1*03:01"),
                   "HLA-DQA1": ("DQA1*01:01", "DQA1*05:01"), "HLA-DQB1": ("DQB1*02:01", "DQB1*05:01")}}


def text(alleles) -> str:
    names = [a["allele"] if isinstance(a, dict) else a for a in alleles]
    return " / ".join(names) or "無法判定"


def show(label: str, result: dict, pgx: dict, truth: dict) -> None:
    reads = result["reads"]
    print(f"\n=== {label}  {result['tools']['preset']}  {result.get('seconds', '?')} 秒  "
          f"reads：{reads['pairs']:,} 對，OptiType 採用 {reads['optitype']:,}")
    print(f"{'基因':<10}{'工具':<10}{'結果':<34}{'品質':<10}對照")
    for row in result["genes"]:
        names = {a["allele"] for a in row["alleles"]}
        quality = "/".join(str(a["quality"]) for a in row["alleles"] if "quality" in a) or "—"
        notes = []
        check = row.get("check")
        if check:
            verdict = {True: "相同", False: "不同", None: "無法比較"}[check["same"]]
            notes.append(f"T1K {text(check['alleles'])}（{verdict}）")
        if pgx.get(row["gene"]):
            notes.append(f"已發布 PGx {text(pgx[row['gene']])}（{'相同' if set(pgx[row['gene']]) == names else '不同'}）")
        if truth.get(row["gene"]):
            notes.append(f"標準答案 {text(truth[row['gene']])}（{'相同' if set(truth[row['gene']]) == names else '不同'}）")
        also = [f"{a['allele']} 也可能是 {'、'.join(a['also'][:4])}" for a in row["alleles"] if a.get("also")]
        print(f"{row['gene']:<10}{row['tool']:<10}{text(row['alleles']):<34}{quality:<10}{'；'.join(notes + also)}")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--sample", nargs="*", default=[], help="case IDs (test type taken from the case)")
    parser.add_argument("--bam", nargs="*", default=[], type=Path)
    parser.add_argument("--wgs", action="store_true", help="the --bam files are WGS (default WES)")
    parser.add_argument("--truth", choices=sorted(TRUTH))
    parser.add_argument("--out", type=Path, default=config.NGS_UI_HOME / "hla_trial", help="default %(default)s")
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()
    problem = hla.tools_error()
    if problem:
        raise SystemExit("ERROR: " + problem)
    items, failed = [], 0
    for sid in args.sample:
        bam = hla.case_bam(sid)
        if bam is None:
            print(f"{sid}: 找不到 BAM", file=sys.stderr)
            failed += 1
            continue
        items.append((sid, bam, hla.case_test_type(sid) != "WES", hla.pgx_alleles(sid)))
    items += [(bam.name.removesuffix(".bam").removesuffix(".aligned.sorted"), bam, args.wgs, {}) for bam in args.bam]
    if not items:
        parser.error("請給 --sample 或 --bam")
    args.out.mkdir(parents=True, exist_ok=True)
    done = {}
    for label, bam, wgs, pgx in items:
        target = args.out / f"{label}.json"
        result = {} if args.force else hla.read_json(target)
        if result.get("bam_signature") != hla.signature(bam):
            log_path = args.out / f"{label}.log"
            print(f"{label}: 分型中（{'WGS' if wgs else 'WES'}，log：{log_path}）…", flush=True)
            work, started = Path(tempfile.mkdtemp(prefix=f".{label}.", dir=args.out)), time.time()
            try:
                with log_path.open("w") as log:
                    result = hla.type_bam(
                        bam, work, wgs=wgs, step=lambda name: print("  " + hla.STEPS[name], flush=True),
                        run=lambda argv: subprocess.run(argv, check=True, stdin=subprocess.DEVNULL,
                                                        stdout=log, stderr=subprocess.STDOUT))
                result["seconds"] = round(time.time() - started)
                hla.atomic_json(target, result)
            except (subprocess.CalledProcessError, RuntimeError, ValueError, OSError) as exc:
                reason = f"代碼 {exc.returncode}" if isinstance(exc, subprocess.CalledProcessError) else exc
                print(f"{label}: 失敗（{reason}），請看 {log_path}", file=sys.stderr)
                failed += 1
                continue
            finally:
                shutil.rmtree(work, ignore_errors=True)
        done[label] = result
        show(label, result, pgx, TRUTH.get(args.truth or "", {}))
    if len(done) > 1:
        print("\n=== 並排比較")
        for gene in hla.REPORTED:
            calls = {label: next((text(r["alleles"]) for r in result["genes"] if r["gene"] == gene), "未偵測到")
                     for label, result in done.items()}
            print(f"{gene:<10}{'全部相同' if len(set(calls.values())) == 1 else '有不同  '}  "
                  + "；".join(f"{label} {value}" for label, value in calls.items()))
    print(f"\n結果檔：{args.out}")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
