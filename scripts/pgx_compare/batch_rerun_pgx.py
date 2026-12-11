#!/usr/bin/env python3
"""Re-run the PGx part of the tertiary Nextflow pipeline for many DRAGEN WGS
samples, once per variant of PGX_GVCF, and compare every variant with the
DRAGEN targeted.json star allele calls (research, read-only for the samples).

Input is recall.tsv from inventory_dragen_pgx.py (sample, bam, bai, vcf,
vcf_index, targeted). The production module is copied and only PGX_GVCF is
changed, exactly as rerun_pgx_nextflow.py does for one sample; everything else
is the production PGX_ANNOTATE (StellarPGx, OptiType, MT-RNR1, PharmCAT,
PGX_PARSE) with the production config and profile.

Samples are processed in chunks. For one chunk every variant runs from the
same launch directory with -resume, so StellarPGx, OptiType and MT-RNR1 run
once per sample and are reused by the other variants. When all variants of a
chunk have finished, the chunk's Nextflow work directory is removed (unless
--keep-work) and the chunk is marked done; running the same command again
continues with the next unfinished chunk.

A failed task is ignored and tagged with its sample. Because a missing sample
can make the production channel joins abort the run, the script then leaves
the failed samples out of the chunk and runs it again (cached tasks are
reused); those samples have no result for any later variant either. Samples without a published
04_mito/{ID}.mito.tsv get NO_FILE for it, as in production; MT-RNR1 then
comes only from PGX_MTRN1 on the BAM.

Output (--out):
  results/<variant>/<ID>/07_pgx, pgx_gvcf   per-sample Nextflow outputs
  chunks/<n>/                                 samplesheet, logs, done.json
  report/per_gene.tsv                         one row per sample and gene
  report/summary.tsv                          concordance with DRAGEN per variant and gene
  report/transitions.tsv                      genes fixed / broken by each variant vs a base
  report/filter_changes.tsv                   calls rewritten by the quality filter
  report/failed_samples.tsv                   samples left out after a failed task
  report/summary.json
The terminal shows only totals.

Variants: NAME:mnp=1,gq=20,dp=10,flt=1,as=ref (see rerun_pgx_nextflow.py).
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
import time
from collections import Counter, defaultdict
from datetime import datetime
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import compare_pgx_methods as cpm  # noqa: E402
import rerun_pgx_nextflow as rr  # noqa: E402

MAX_ATTEMPTS = 5
DEFAULT_VARIANTS = ("prod:mnp=1", "m0:mnp=0", "m0_flt:mnp=0,flt=1", "m0_gq20:mnp=0,gq=20")
TERTIARY_ROOTS = ("/datalake_Intermediate/pipeline/tertiary_output",
                  "/home/datalake_Intermediate/pipeline/tertiary_output")
PUBLISHED = "published"
DRAGEN = "dragen"

PGX_BATCH_NF = """\
// NGS-UI PGx comparison: production PGX_ANNOTATE for the samples in a TSV.
nextflow.enable.dsl = 2

include { PGX_ANNOTATE } from './modules/pgx_annotation.nf'

workflow {
    def rows = Channel.fromPath(params.pgx_samplesheet, checkIfExists: true)
        .splitCsv(header: true, sep: '\\t')
    def wgs_ch = rows.map { r -> tuple(r.sample, params.pgx_pipeline_type,
        file(r.vcf, checkIfExists: true), file(r.vcf_index, checkIfExists: true),
        file(r.bam, checkIfExists: true), file(r.bai, checkIfExists: true)) }
    // Samples without a published 04_mito TSV get NO_FILE, as production does
    // when the mito channel has no entry for a sample.
    def mito_ch = rows.map { r -> tuple(r.sample,
        r.mito_tsv ? file(r.mito_tsv, checkIfExists: true) : file("NO_FILE")) }
    def targeted_ch = rows.filter { r -> r.targeted }
        .map { r -> tuple(r.sample, file(r.targeted, checkIfExists: true)) }
    PGX_ANNOTATE(wgs_ch, Channel.empty(), mito_ch, targeted_ch)
}
"""

FAILED_TASK = re.compile(r"Process `([^`]*?) \((.+?)\)` terminated with an error.*Error is ignored")
ERROR_STRATEGY = """
// NGS-UI PGx comparison: a failed task is skipped and tagged with the sample
// so the batch script can leave that sample out and run the chunk again.
process {
  withName: '.*' {
    errorStrategy = 'ignore'
    tag = { sample_id }
  }
}
"""


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def fmt_time(seconds):
    seconds = int(seconds)
    h, rem = divmod(seconds, 3600)
    return f"{h} 小時 {rem // 60} 分" if h else f"{rem // 60} 分 {rem % 60} 秒"


# ------------------------------------------------------------- samples -----
def first_dir(paths):
    return next((Path(p) for p in paths if p and Path(p).is_dir()), None)


def read_recall(path):
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    need = ("sample", "bam", "bai", "vcf", "vcf_index", "targeted")
    if rows and any(k not in rows[0] for k in need):
        raise SystemExit(f"{path} 缺少欄位：" + ", ".join(k for k in need if k not in rows[0]))
    seen, out = set(), []
    for r in rows:
        sid = (r.get("sample") or "").strip()
        if sid and sid not in seen:
            seen.add(sid)
            out.append(r)
    return out


def tertiary_dir(troot, sid):
    """The DRAGEN tertiary output folder of a source sample, if registered."""
    if troot is None:
        return None
    for name in (f"{sid}-dragen", sid):
        d = troot / name
        if (d / "07_pgx").is_dir() or (d / "04_mito").is_dir():
            return d
    return None


def sample_rows(recall, troot):
    rows = []
    for r in recall:
        sid = r["sample"]
        tdir = tertiary_dir(troot, sid)
        mito = tdir / "04_mito" / f"{sid}.mito.tsv" if tdir else None
        published = tdir / "07_pgx" if tdir and (tdir / "07_pgx" / f"{sid}.pharmcat.report.json").is_file() else None
        rows.append({"sample": sid, "vcf": r["vcf"], "vcf_index": r["vcf_index"], "bam": r["bam"],
                     "bai": r["bai"], "targeted": r["targeted"],
                     "mito_tsv": str(mito) if mito and mito.is_file() else "",
                     "published": str(published or "")})
    return rows


def write_tsv(path, rows, fields):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        for row in rows:
            w.writerow(row)


# ------------------------------------------------------------ running ------
def run_nextflow(name, *, code, wrapper, params_file, launch, work, logfile, profile, env_script, nextflow):
    cmd = [nextflow, "-c", str(wrapper), "run", str(code / "pgx_batch.nf"), "-profile", profile,
           "-work-dir", str(work), "-params-file", str(params_file), "-ansi-log", "false", "-resume"]
    env = (f"if [ -f {shlex.quote(env_script)} ]; then source {shlex.quote(env_script)}; fi; "
           if env_script else "")
    shell = f"umask 0002; {env}exec {shlex.join(cmd)}"
    launch.mkdir(parents=True, exist_ok=True)
    logfile.parent.mkdir(parents=True, exist_ok=True)
    counts = Counter()
    failed = {}
    with open(logfile, "a", buffering=1) as fh:  # line-buffered so tail -f shows progress
        fh.write(f"# cd {launch} && bash -lc {shlex.quote(shell)}\n")
        proc = subprocess.Popen(["bash", "-lc", shell], cwd=launch, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, text=True, bufsize=1)
        for line in proc.stdout:
            fh.write(line)
            if "Submitted process >" in line:
                counts["submitted"] += 1
            elif "Cached process >" in line:
                counts["cached"] += 1
            m = FAILED_TASK.search(line)
            if m:
                failed.setdefault(m.group(2), m.group(1).rsplit(":", 1)[-1])
            if "ERROR ~" in line or "Error is ignored" in line:
                counts["errors"] += 1
                print(f"    [{name}] {line.rstrip()}", flush=True)
        rc = proc.wait()
    return rc, counts, failed


def processes_without_sample_id(text):
    names = []
    for m in re.finditer(r"\nprocess\s+(\w+)\s*\{", text):
        nxt = re.compile(r"\n(?:process|workflow)\s+\w+").search(text, m.end())
        block = text[m.end():nxt.start() if nxt else len(text)]
        if not re.search(r"val\(sample_id\)", block):
            names.append(m.group(1))
    return names


def du_bytes(path):
    total = 0
    for root, _, files in os.walk(path):
        for f in files:
            try:
                total += os.lstat(os.path.join(root, f)).st_size
            except OSError:
                pass
    return total


def run_chunks(samples, variants, args, out, module_text, config, profile, env_script):
    chunk_size = max(1, args.chunk_size)
    chunks = [samples[i:i + chunk_size] for i in range(0, len(samples), chunk_size)]
    wrapper = out / "pgx_compare.config"
    wrapper.write_text(rr.wrapper_config(config, out, profile) + ERROR_STRATEGY)
    codes = {}
    for v in variants:
        code = out / "code" / v["name"]
        (code / "modules").mkdir(parents=True, exist_ok=True)
        (code / "modules" / "pgx_annotation.nf").write_text(rr.patch_module(module_text, v))
        (code / "pgx_batch.nf").write_text(PGX_BATCH_NF)
        codes[v["name"]] = code
        log(f"變體 {v['name']}：{rr.describe(v)}")
    if args.dry_run:
        log(f"已產生 {out}/code 與 {wrapper}（--dry-run 未執行）；共 {len(chunks)} 批")
        return True

    done_before = sum(1 for i in range(len(chunks)) if (out / "chunks" / f"{i:04d}" / "done.json").is_file())
    log(f"共 {len(samples)} 例，每批 {chunk_size} 例，{len(chunks)} 批；已完成 {done_before} 批")
    spent, ran = 0.0, 0
    for i, chunk in enumerate(chunks):
        cdir = out / "chunks" / f"{i:04d}"
        if (cdir / "done.json").is_file():
            continue
        sheet = cdir / "samplesheet.tsv"
        fields = ["sample", "vcf", "vcf_index", "bam", "bai", "targeted", "mito_tsv"]
        write_tsv(sheet, chunk, fields)
        logs = cdir / "logs"
        if logs.exists():
            shutil.rmtree(logs)
        started = time.monotonic()
        status, failed = {}, {}
        for v in variants:
            params = {"out_dir": str(out / "results" / v["name"]), "pgx_samplesheet": str(sheet),
                      "pgx_pipeline_type": "dragen"}
            params_file = cdir / f"params.{v['name']}.json"
            params_file.write_text(json.dumps(params, indent=2) + "\n")
            t0 = time.monotonic()
            total = Counter()
            for attempt in range(1, MAX_ATTEMPTS + 1):
                rc, counts, bad = run_nextflow(
                    v["name"], code=codes[v["name"]], wrapper=wrapper, params_file=params_file,
                    launch=cdir / "launch", work=cdir / "work", logfile=logs / f"{v['name']}.log",
                    profile=profile, env_script=env_script, nextflow=args.nextflow)
                total.update(counts)
                new = {k: f"{v['name']}:{p}" for k, p in bad.items() if k not in failed}
                failed.update(new)
                if new:
                    # Leave the failed samples out of this and later variants.
                    write_tsv(sheet, [s for s in chunk if s["sample"] not in failed], fields)
                    log(f"  第 {i + 1}/{len(chunks)} 批 {v['name']}：{len(new)} 例失敗，排除後"
                        + ("重跑" if rc != 0 else "繼續") + "：" + "，".join(f"{k}（{bad[k]}）" for k in new))
                if rc == 0 or not new:
                    break
            status[v["name"]] = {"exit": rc, "seconds": round(time.monotonic() - t0), **total}
            log(f"  第 {i + 1}/{len(chunks)} 批 {v['name']}：{'完成' if rc == 0 else f'失敗 exit {rc}'}，"
                f"{fmt_time(time.monotonic() - t0)}（新跑 {total['submitted']}、沿用 {total['cached']}"
                + (f"、錯誤 {total['errors']}" if total["errors"] else "") + "）")
            if rc != 0:
                log(f"Nextflow 失敗，停止。Log：{logs / (v['name'] + '.log')}"
                    "；修正後重跑同一指令會從這一批繼續")
                return False
        work_bytes = du_bytes(cdir / "work") if (cdir / "work").exists() else 0
        if not args.keep_work:
            shutil.rmtree(cdir / "work", ignore_errors=True)
        seconds = time.monotonic() - started
        (cdir / "done.json").write_text(json.dumps({
            "samples": [s["sample"] for s in chunk], "failed": failed, "variants": status,
            "seconds": round(seconds),
            "work_bytes": work_bytes, "finished": datetime.now().isoformat(timespec="seconds")},
            indent=2) + "\n")
        spent += seconds
        ran += 1
        left = sum(1 for j in range(i + 1, len(chunks))
                   if not (out / "chunks" / f"{j:04d}" / "done.json").is_file())
        log(f"第 {i + 1}/{len(chunks)} 批完成：{fmt_time(seconds)}，暫存 {work_bytes / 1e9:.1f} GB"
            + ("（已刪除）" if not args.keep_work else "")
            + (f"；剩 {left} 批，預估 {fmt_time(spent / ran * left)}" if left else ""))
    return True


# ------------------------------------------------------------- report ------
def gene_results(pgx_dir, sid):
    rep = Path(pgx_dir) / f"{sid}.pharmcat.report.json"
    if not rep.is_file():
        return None
    try:
        genes = cpm.pharmcat_genes(rep)
    except (OSError, ValueError):
        return None
    tsv = cpm.pgx_tsv_genes(Path(pgx_dir) / f"{sid}.pgx.tsv")
    for g in ("MT-RNR1", "CYP2D6", "HLA-A", "HLA-B"):
        if g in tsv and not (genes.get(g) or {}).get("labels"):
            genes[g] = tsv[g]
    return genes


def read_changes(path):
    if not Path(path).is_file():
        return []
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def build_report(samples, variants, out, base_names):
    canon, rule_name = cpm.comparer()
    names = [v["name"] for v in variants]
    per_gene, changes = [], []
    tally = {c: {g: Counter() for g in cpm.GENES} for c in names + [PUBLISHED]}
    flags = defaultdict(dict)       # (sample, gene) -> {column: True/False/None}
    have = Counter()
    mnp_samples = Counter()
    for s in samples:
        sid = s["sample"]
        try:
            dragen = cpm.dragen_genes(s["targeted"])
        except (OSError, ValueError):
            dragen = None
        cols = {}
        for v in names:
            res = gene_results(out / "results" / v / sid / "07_pgx", sid)
            cols[v] = res
            if res is not None:
                have[v] += 1
            gdir = out / "results" / v / sid / "pgx_gvcf"
            for c in read_changes(gdir / f"{sid}.pgx_filter_changes.tsv"):
                changes.append({"sample": sid, "variant": v, **c})
            vcf = gdir / f"{sid}.pharmcat.vcf.gz"
            if vcf.is_file() and cpm.mnp_records(vcf):
                mnp_samples[v] += 1
        if s.get("published"):
            cols[PUBLISHED] = gene_results(s["published"], sid)
            if cols[PUBLISHED] is not None:
                have[PUBLISHED] += 1
        if dragen is not None:
            have[DRAGEN] += 1
        for g in cpm.GENES:
            d_labels = ((dragen or {}).get(g) or {}).get("labels") or []
            row = {"sample": sid, "gene": g, DRAGEN: "; ".join(d_labels) or "—"}
            for c, res in cols.items():
                if res is None:
                    row[c], row[f"{c}=D"] = "", "no_result"
                    tally[c][g]["no_result"] += 1
                    continue
                labels = (res.get(g) or {}).get("labels") or []
                row[c] = "; ".join(labels) or "—"
                same = cpm.same(canon, g, labels, d_labels) if dragen is not None else None
                row[f"{c}=D"] = "na" if same is None else ("=" if same else "≠")
                tally[c][g]["na" if same is None else ("equal" if same else "diff")] += 1
                flags[(sid, g)][c] = same
                if same is False:
                    row[f"{c}_calls"] = " | ".join((res.get(g) or {}).get("calls") or [])
            if any(row.get(f"{c}=D") == "≠" for c in cols):
                row["dragen_missing_sites"] = " | ".join(((dragen or {}).get(g) or {}).get("calls") or [])
            per_gene.append(row)

    rep = out / "report"
    cols_all = names + [PUBLISHED]
    fields = ["sample", "gene", DRAGEN]
    for c in cols_all:
        fields += [c, f"{c}=D"]
    fields += [f"{c}_calls" for c in cols_all] + ["dragen_missing_sites"]
    write_tsv(rep / "per_gene.tsv", per_gene, fields)

    summary_rows = []
    for c in cols_all:
        for g in list(cpm.GENES) + ["ALL"]:
            t = Counter()
            if g == "ALL":
                for gg in cpm.GENES:
                    t.update(tally[c][gg])
            else:
                t = tally[c][g]
            n = t["equal"] + t["diff"]
            summary_rows.append({"column": c, "gene": g, "compared": n, "equal": t["equal"], "diff": t["diff"],
                                 "not_comparable": t["na"], "no_result": t["no_result"],
                                 "concordance": f"{t['equal'] / n:.4f}" if n else ""})
    write_tsv(rep / "summary.tsv", summary_rows,
              ["column", "gene", "compared", "equal", "diff", "not_comparable", "no_result", "concordance"])

    trans_rows = []
    for base in base_names:
        for v in names:
            if v == base:
                continue
            for g in list(cpm.GENES) + ["ALL"]:
                t = Counter()
                for (sid, gene), f in flags.items():
                    if g != "ALL" and gene != g:
                        continue
                    a, b = f.get(base), f.get(v)
                    if a is None or b is None:
                        continue
                    t["fixed" if (not a and b) else "broken" if (a and not b) else
                      "both_equal" if a else "both_diff"] += 1
                trans_rows.append({"base": base, "variant": v, "gene": g, **{k: t[k] for k in
                                   ("fixed", "broken", "both_equal", "both_diff")}})
    write_tsv(rep / "transitions.tsv", trans_rows,
              ["base", "variant", "gene", "fixed", "broken", "both_equal", "both_diff"])

    ch_fields = ["sample", "variant", "CHROM", "POS", "REF", "ALT", "GT", "GQ", "DP", "AD", "FILTER", "NEW_GT"]
    write_tsv(rep / "filter_changes.tsv", changes, ch_fields)

    failed = {}
    for f in sorted((out / "chunks").glob("*/done.json")):
        failed.update(json.loads(f.read_text()).get("failed") or {})
    write_tsv(rep / "failed_samples.tsv", [{"sample": k, "variant_process": v} for k, v in sorted(failed.items())],
              ["sample", "variant_process"])
    summary = {"rule": rule_name, "samples": len(samples), "results": dict(have),
               "failed_samples": len(failed),
               "variants": {v["name"]: rr.describe(v) for v in variants},
               "mnp_samples": dict(mnp_samples),
               "filter_changes": dict(Counter(c["variant"] for c in changes)),
               "concordance": {r["column"] + "|" + r["gene"]: r for r in summary_rows},
               "transitions": trans_rows}
    (rep / "summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n")
    print_report(summary, summary_rows, trans_rows, cols_all, base_names, names, rep)


def print_report(summary, summary_rows, trans_rows, cols, base_names, names, rep):
    by = {(r["column"], r["gene"]): r for r in summary_rows}
    print()
    print(f"===== 與 DRAGEN targeted.json 的一致率（比對規則：{summary['rule']}）=====")
    print(f"個案 {summary['samples']}；有結果：" + "，".join(f"{k} {v}" for k, v in summary["results"].items()))
    if summary["failed_samples"]:
        print(f"Nextflow 失敗而排除的個案 {summary['failed_samples']}（見 failed_samples.tsv）")
    for v, text in summary["variants"].items():
        print(f"  {v}：{text}")
    shown = [c for c in cols if by.get((c, "ALL"), {}).get("compared")]
    width = 16
    print(f"{'gene':8s} " + " ".join(f"{c[:width]:>{width}s}" for c in shown))
    for g in list(cpm.GENES) + ["ALL"]:
        cells = []
        for c in shown:
            r = by[(c, g)]
            cells.append(f"{r['equal']}/{r['compared']}" + (f" {100 * r['equal'] / r['compared']:.1f}%"
                                                              if r["compared"] else ""))
        print(f"{g:8s} " + " ".join(f"{x:>{width}s}" for x in cells))
    print("（格式：一致數/可比較數；無結果與無法比較另見 summary.tsv）")
    for base in base_names:
        rows = [r for r in trans_rows if r["base"] == base and r["gene"] == "ALL"]
        if not rows:
            continue
        print()
        print(f"===== 相對 {base}：改成與 DRAGEN 一致（fixed）／原本一致變成不一致（broken）=====")
        for r in rows:
            genes = [t for t in trans_rows if t["base"] == base and t["variant"] == r["variant"]
                     and t["gene"] != "ALL" and (t["fixed"] or t["broken"])]
            detail = "，".join(f"{t['gene']} +{t['fixed']}/-{t['broken']}" for t in genes)
            print(f"  {r['variant']:12s} fixed {r['fixed']:5d}  broken {r['broken']:5d}"
                  + (f"  （{detail}）" if detail else ""))
    if summary["filter_changes"]:
        print()
        print("被過濾改寫的呼叫數：" + "，".join(f"{k} {v}" for k, v in summary["filter_changes"].items()))
    if summary["mnp_samples"]:
        print("PGX_GVCF 有合併成 MNP 紀錄的個案數：" + "，".join(f"{k} {v}" for k, v in summary["mnp_samples"].items()))
    print()
    print(f"報告在 {rep}：summary.tsv、transitions.tsv、per_gene.tsv（每例每基因）、filter_changes.tsv")


# --------------------------------------------------------------- main ------
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--recall", required=True, help="inventory_dragen_pgx.py 輸出的 recall.tsv")
    ap.add_argument("--out", required=True, help="輸出目錄（放得下一批的 Nextflow 暫存）")
    ap.add_argument("--limit", type=int, help="只跑前 N 例（試跑用）")
    ap.add_argument("--sample", action="append", help="只跑這些 ID（可重複）")
    ap.add_argument("--chunk-size", type=int, default=50)
    ap.add_argument("--variant", action="append",
                    help="可重複，給了就取代預設 " + " ".join(DEFAULT_VARIANTS))
    ap.add_argument("--base", action="append", help="transitions 的比較基準變體（預設 prod 與 m0）")
    ap.add_argument("--tertiary-root", help="三級輸出根目錄（找 04_mito 與已發布 07_pgx）")
    ap.add_argument("--code-dir")
    ap.add_argument("--config")
    ap.add_argument("--profile")
    ap.add_argument("--env-script")
    ap.add_argument("--nextflow", default="nextflow")
    ap.add_argument("--keep-work", action="store_true", help="每批完成後保留 Nextflow work")
    ap.add_argument("--dry-run", action="store_true", help="只產生程式，不執行")
    ap.add_argument("--report-only", action="store_true", help="不執行，只用既有結果出報告")
    args = ap.parse_args(argv)

    variants = [rr.parse_variant(s) for s in (args.variant or DEFAULT_VARIANTS)]
    names = [v["name"] for v in variants]
    if len(set(names)) != len(names):
        raise SystemExit("變體名稱重複")
    base_names = [b for b in (args.base or ["prod", "m0"]) if b in names]
    out = Path(args.out).resolve()
    out.mkdir(parents=True, exist_ok=True)

    recall = read_recall(args.recall)
    if args.sample:
        wanted = set(args.sample)
        recall = [r for r in recall if r["sample"] in wanted]
    if args.limit:
        recall = recall[:args.limit]
    if not recall:
        raise SystemExit("沒有要跑的個案")
    troot = first_dir([args.tertiary_root] if args.tertiary_root else TERTIARY_ROOTS)
    samples = sample_rows(recall, troot)
    write_tsv(out / "samples.tsv", samples,
              ["sample", "vcf", "vcf_index", "bam", "bai", "targeted", "mito_tsv", "published"])
    log(f"個案 {len(samples)}；有 04_mito {sum(1 for s in samples if s['mito_tsv'])}；"
        f"已發布 07_pgx {sum(1 for s in samples if s['published'])}（三級根目錄 {troot or '找不到'}）")

    if not args.report_only:
        code_dir = Path(args.code_dir or os.environ.get("NGS_UI_TERTIARY_CODE_DIR")
                        or next((d for d in rr.CODE_DIRS if Path(d).is_dir()), rr.CODE_DIRS[0]))
        config = Path(args.config or code_dir / "nextflow_tertiary.config")
        profile = args.profile or os.environ.get("NGS_UI_TERTIARY_PROFILE") or (
            "dgx" if str(code_dir).startswith("/datalake") else "dgm")
        env_script = args.env_script if args.env_script is not None else (
            os.environ.get("NGS_UI_TERTIARY_ENV_SCRIPT")
            or next((e for e in rr.ENV_SCRIPTS if Path(e).is_file()), ""))
        module = code_dir / "modules" / "pgx_annotation.nf"
        for p in (module, config):
            if not p.is_file():
                raise SystemExit(f"找不到 {p}")
        if shutil.which(args.nextflow) is None and not env_script and not args.dry_run:
            raise SystemExit(f"找不到 {args.nextflow}，請用 --nextflow 或 --env-script")
        log(f"程式 {code_dir}；config {config}；profile {profile}；env {env_script or '（不 source）'}")
        untagged = processes_without_sample_id(module.read_text())
        if untagged:
            log("注意：這些 process 沒有 sample_id 輸入，失敗時無法自動排除個案：" + "，".join(untagged))
        ok = run_chunks(samples, variants, args, out, module.read_text(), config, profile, env_script)
        if args.dry_run:
            return 0
        if not ok:
            build_report(samples, variants, out, base_names)
            return 1
    build_report(samples, variants, out, base_names)
    return 0


if __name__ == "__main__":
    sys.exit(main())
