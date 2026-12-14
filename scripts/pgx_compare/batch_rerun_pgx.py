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
  report/summary.tsv                          concordance with DRAGEN per variant and gene,
                                              by the NGS-UI rules (load_pgx + compare_gene)
  report/transitions.tsv                      genes fixed / broken by each variant vs a base
  report/filter_changes.tsv                   calls rewritten by the quality filter
  report/failed_samples.tsv                   samples left out after a failed task
  report/process_time.tsv                     per-process run time (chunks/<n>/logs/*.trace.*.txt)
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
// Per-task timing for the research record (file set with -with-trace).
trace.overwrite = true
trace.raw = true
trace.fields = 'task_id,hash,process,tag,status,exit,cpus,memory,realtime,duration,%cpu,peak_rss'
"""


RESOURCE_KEYS = {"cpus": r"\d+", "maxForks": r"\d+", "memory": r"\d+(\.\d+)?\s*\.?\s*(GB|MB)"}


def resource_config(specs):
    """--resource PGX_OPTITYPE:cpus=4,memory=16GB,maxForks=6 -> withName overrides.

    These only change how many tasks the local executor runs at once; Apptainer
    sets no memory limit. A cpus change also changes the hash of processes whose
    script uses task.cpus, so they run again once.
    """
    blocks = []
    for spec in specs or []:
        name, sep, rest = spec.partition(":")
        if not sep or not re.fullmatch(r"[A-Z0-9_]+", name):
            raise SystemExit(f"--resource 格式錯誤：{spec}（例：PGX_OPTITYPE:cpus=4,memory=16GB）")
        lines = []
        for item in rest.split(","):
            key, eq, value = item.strip().partition("=")
            pattern = RESOURCE_KEYS.get(key)
            if not eq or not pattern or not re.fullmatch(pattern, value.strip()):
                raise SystemExit(f"--resource 不支援：{item}（可用 cpus、memory、maxForks）")
            value = value.strip()
            if key == "memory":
                num, unit = re.fullmatch(r"(\d+(?:\.\d+)?)\s*\.?\s*(GB|MB)", value).groups()
                value = f"'{num} {unit}'"
            lines.append(f"    {key} = {value}")
        blocks.append(f"  withName: '{name}' {{\n" + "\n".join(lines) + "\n  }")
    if not blocks:
        return ""
    return "// --resource overrides\nprocess {\n" + "\n".join(blocks) + "\n}\n"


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
def run_nextflow(name, *, code, wrapper, params_file, launch, work, logfile, profile, env_script, nextflow,
                 trace=None):
    cmd = [nextflow, "-c", str(wrapper), "run", str(code / "pgx_batch.nf"), "-profile", profile,
           "-work-dir", str(work), "-params-file", str(params_file), "-ansi-log", "false", "-resume"]
    if trace:
        cmd += ["-with-trace", str(trace)]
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
    wrapper.write_text(rr.wrapper_config(config, out, profile) + ERROR_STRATEGY
                       + resource_config(args.resource))
    codes = {}
    extra_params = {}
    if args.skip_optitype:
        extra_params = skip_optitype_params(module_text)
        log("不跑 OptiType（--run_pgx_hla false）：HLA-A／HLA-B 這次沒有結果，其他基因照常")
    if args.reuse_optitype:
        reuse_dir = out / "reuse" / "optitype"
        n = stage_optitype(samples, reuse_dir)
        module_text = reuse_optitype(module_text, reuse_dir)
        log(f"沿用已發布 OptiType 結果 {n}/{len(samples)} 例，其餘照常跑 OptiType")
    for v in variants:
        code = out / "code" / v["name"]
        (code / "modules").mkdir(parents=True, exist_ok=True)
        (code / "modules" / "pgx_annotation.nf").write_text(publish_mtrn1(rr.patch_module(module_text, v)))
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
                      "pgx_pipeline_type": "dragen", **extra_params}
            params_file = cdir / f"params.{v['name']}.json"
            params_file.write_text(json.dumps(params, indent=2) + "\n")
            t0 = time.monotonic()
            total = Counter()
            for attempt in range(1, MAX_ATTEMPTS + 1):
                rc, counts, bad = run_nextflow(
                    v["name"], code=codes[v["name"]], wrapper=wrapper, params_file=params_file,
                    launch=cdir / "launch", work=cdir / "work", logfile=logs / f"{v['name']}.log",
                    profile=profile, env_script=env_script, nextflow=args.nextflow,
                    trace=logs / f"{v['name']}.trace.{attempt}.txt")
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
def process_times(out):
    """Tasks that actually ran (not cached), from every chunk's trace files."""
    rows = defaultdict(list)
    for trace in sorted((Path(out) / "chunks").glob("*/logs/*.trace.*.txt")):
        with open(trace, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r.get("status") != "COMPLETED":
                    continue
                try:
                    real = int(r.get("realtime") or 0) / 1000
                    cpus = int(r.get("cpus") or 1)
                    rss = int(r.get("peak_rss") or 0)
                except ValueError:
                    continue
                rows[(r.get("process") or "").rsplit(":", 1)[-1]].append((real, cpus, rss))
    table = []
    for proc, items in sorted(rows.items()):
        reals = sorted(x[0] for x in items)
        table.append({
            "process": proc, "tasks": len(items),
            "median_min": round(reals[len(reals) // 2] / 60, 1),
            "max_min": round(reals[-1] / 60, 1),
            "cpus": max(x[1] for x in items),
            "cpu_hours": round(sum(x[0] * x[1] for x in items) / 3600, 1),
            "max_rss_gb": round(max(x[2] for x in items) / 1e9, 1)})
    return table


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


MTRN1_SITES = {827: "m.827A>G", 1494: "m.1494C>T", 1555: "m.1555A>G"}


def publish_mtrn1(text):
    """Also publish PGX_MTRN1's chrM mpileup VCF (does not change task hashes)."""
    head = "process PGX_MTRN1 {"
    if text.count(head) != 1:
        return text
    start = text.index(head)
    m = re.compile(r"\n(?:process|workflow)\s+\w+").search(text, start + len(head))
    end = m.start() if m else len(text)
    block = text[start:end]
    if "publishDir" in block or block.count("\n    containerOptions") != 1:
        return text
    block = block.replace("\n    containerOptions",
                          "\n    publishDir \"${params.out_dir}/${sample_id}/pgx_mtrn1\", mode: 'copy'\n"
                          "\n    containerOptions", 1)
    return text[:start] + block + text[end:]


def reuse_optitype(text, reuse_dir):
    """PGX_OPTITYPE copies {reuse_dir}/{ID}.optitype.tsv when present (published
    OptiType result) and runs OptiType only for samples without one."""
    head = "process PGX_OPTITYPE {"
    if text.count(head) != 1:
        raise rr.PatchError("找不到唯一的 process PGX_OPTITYPE")
    start = text.index(head)
    m = re.compile(r"\n(?:process|workflow)\s+\w+").search(text, start + len(head))
    end = m.start() if m else len(text)
    block = text[start:end]
    hits = list(re.finditer(r"\n    script:\s*\n    \"\"\"\n", block))
    if len(hits) != 1:
        raise rr.PatchError(f"PGX_OPTITYPE 的 script 區塊出現 {len(hits)} 次（預期 1 次）")
    src = f"{reuse_dir}/${{sample_id}}.optitype.tsv"
    snippet = (f"    if [ -s '{src}' ]; then\n"
               f"        cp '{src}' ${{sample_id}}.optitype.tsv\n"
               f"        echo \"[PGX_OPTITYPE] ${{sample_id}} reused published OptiType result\" >&2\n"
               f"        exit 0\n"
               f"    fi\n")
    at = hits[0].end()
    block = block[:at] + snippet + block[at:]
    return text[:start] + block + text[end:]


def skip_optitype_params(text):
    """Nextflow params that turn off PGX_HLA_EXTRACT/PGX_OPTITYPE in the official module
    (PharmCAT then gets no HLA outside call, as for WES)."""
    if not re.search(r"\bif\s*\(\s*params\.run_pgx_hla\s*\)", text):
        raise rr.PatchError("正式 pgx_annotation.nf 沒有 params.run_pgx_hla 開關，無法略過 OptiType")
    return {"run_pgx_hla": False}


def stage_optitype(samples, reuse_dir):
    """Copy each sample's published {ID}.optitype.tsv into reuse_dir; return how many."""
    reuse_dir.mkdir(parents=True, exist_ok=True)
    n = 0
    for s in samples:
        src = Path(s["published"]) / f"{s['sample']}.optitype.tsv" if s.get("published") else None
        if src and src.is_file() and src.stat().st_size > 0:
            shutil.copyfile(src, reuse_dir / src.name)
            n += 1
    return n


def mtrn1_mpileup(path):
    """GT/DP at the three CPIC MT-RNR1 sites from the PGX_MTRN1 VCF (None if absent)."""
    if not Path(path).is_file():
        return None
    sites = {}
    with cpm._open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 10 or not f[1].isdigit() or int(f[1]) not in MTRN1_SITES:
                continue
            fmt = dict(zip(f[8].split(":"), f[9].split(":")))
            info = dict(x.split("=", 1) for x in f[7].split(";") if "=" in x)
            gt = fmt.get("GT", ".")
            alt = f[4] if f[4] not in (".", "<*>") else ""
            sites[int(f[1])] = {"gt": gt, "alt": alt.replace(",<*>", ""),
                                "dp": fmt.get("DP") or info.get("DP") or "."}
    return sites


def mtrn1_text(sites):
    if sites is None:
        return ""
    parts = []
    for pos, name in MTRN1_SITES.items():
        d = sites.get(pos)
        parts.append(f"{name} " + ("無資料" if d is None else f"GT={d['gt']} DP={d['dp']}"))
    return "; ".join(parts)


def mtrn1_carrier(sites):
    """True if mpileup calls a non-reference allele at any CPIC site."""
    if sites is None:
        return None
    return any(any(a not in ("0", ".") for a in re.split(r"[/|]", d["gt"])) for d in sites.values())


def platform_rules(backend=None):
    """NGS-UI load_pgx + compare_gene (the rules the UI shows), or None."""
    bases = [Path(backend)] if backend else [Path.cwd() / "backend",
                                             Path(__file__).resolve().parents[2] / "backend"]
    for base in bases:
        if (base / "app/services/pgx_concordance.py").is_file():
            sys.path.insert(0, str(base.resolve()))
            try:
                from app.adapters.pgx_tsv import load_pgx  # noqa: E402
                from app.services import pgx_concordance as pc  # noqa: E402
            except Exception as exc:  # pragma: no cover - depends on host
                log(f"無法載入 NGS-UI 比對程式（{exc}），改用只比 genotype 字串的規則")
                return None
            return load_pgx, pc
    return None


def dragen_mapping(path):
    data = json.loads(Path(path).read_text())
    mapping = {x["gene"]: x for x in data.get("locusAnnotations") or [] if isinstance(x, dict) and x.get("gene")}
    for key in ("cyp2d6", "cyp2b6"):
        if isinstance(data.get(key), dict):
            mapping[key.upper()] = data[key]
    return mapping


STATUS_MARK = {"same": "=", "phase_compatible": "≈", "different": "≠", "uncomparable": "?", "unavailable": "na"}
STATUS_KEY = {"same": "equal", "phase_compatible": "phase", "different": "diff", "uncomparable": "uncomparable",
              "unavailable": "na"}


def build_report(samples, variants, out, base_names, backend=None):
    plat = platform_rules(backend)
    if plat:
        load_pgx, pc = plat
        rule_name = f"NGS-UI pgx_concordance RULE_VERSION {pc.RULE_VERSION}（與平台畫面相同）"
    else:
        canon, rule_name = cpm.comparer()
        rule_name += "（只比 genotype 字串）"
    names = [v["name"] for v in variants]
    per_gene, changes = [], []
    tally = {c: {g: Counter() for g in cpm.GENES} for c in names + [PUBLISHED]}
    flags = defaultdict(dict)       # (sample, gene) -> {column: True/False/None}
    have = Counter()
    mnp_samples = Counter()
    mt = Counter()
    for s in samples:
        sid = s["sample"]
        try:
            dragen = cpm.dragen_genes(s["targeted"])
            mapping = dragen_mapping(s["targeted"])
        except (OSError, ValueError):
            dragen, mapping = None, {}
        cols, dirs = {}, {}
        mtrn1 = None
        for v in names:
            pdir = out / "results" / v / sid / "07_pgx"
            res = gene_results(pdir, sid)
            cols[v], dirs[v] = res, pdir
            if res is not None:
                have[v] += 1
            gdir = out / "results" / v / sid / "pgx_gvcf"
            for c in read_changes(gdir / f"{sid}.pgx_filter_changes.tsv"):
                changes.append({"sample": sid, "variant": v, **c})
            vcf = gdir / f"{sid}.pharmcat.vcf.gz"
            if vcf.is_file() and cpm.mnp_records(vcf):
                mnp_samples[v] += 1
            if mtrn1 is None:
                mtrn1 = mtrn1_mpileup(out / "results" / v / sid / "pgx_mtrn1" / f"{sid}.mtrn1.vcf.gz")
        if s.get("published"):
            cols[PUBLISHED] = gene_results(s["published"], sid)
            dirs[PUBLISHED] = Path(s["published"])
            if cols[PUBLISHED] is not None:
                have[PUBLISHED] += 1
        if dragen is not None:
            have[DRAGEN] += 1
        if mtrn1 is not None:
            mt["mpileup"] += 1
            mt["mpileup_carrier"] += bool(mtrn1_carrier(mtrn1))
        payloads = {}
        if plat:
            for c, res in cols.items():
                if res is None:
                    continue
                try:
                    payloads[c] = load_pgx(dirs[c] / f"{sid}.pgx.tsv", dirs[c] / f"{sid}.pharmcat.report.json")
                except Exception as exc:  # one bad report must not stop the report
                    log(f"  {sid} {c}：平台無法讀取 PGx 結果（{exc}）")
        for g in cpm.GENES:
            d_labels = ((dragen or {}).get(g) or {}).get("labels") or []
            row = {"sample": sid, "gene": g, DRAGEN: "; ".join(d_labels) or "—"}
            if plat and g in mapping:
                row[DRAGEN] = str(mapping[g].get("genotype") or "—")
            if g == "MT-RNR1":
                row["mtrn1_mpileup"] = mtrn1_text(mtrn1)
            for c, res in cols.items():
                if res is None:
                    row[c], row[f"{c}=D"] = "", "no_result"
                    tally[c][g]["no_result"] += 1
                    continue
                if plat and c in payloads:
                    r = pc.compare_gene(g, (payloads[c].get("genes") or {}).get(g) or {}, mapping.get(g) or {})
                    status = r["status"] if dragen is not None else "unavailable"
                    row[c] = "; ".join(r["platform_genotypes"]) or "—"
                else:
                    labels = (res.get(g) or {}).get("labels") or []
                    row[c] = "; ".join(labels) or "—"
                    same = cpm.same(canon, g, labels, d_labels) if dragen is not None and not plat else None
                    status = "unavailable" if same is None else ("same" if same else "different")
                row[f"{c}=D"] = STATUS_MARK[status]
                tally[c][g][STATUS_KEY[status]] += 1
                ok = {"same": True, "phase_compatible": True, "different": False}.get(status)
                flags[(sid, g)][c] = ok
                if ok is False:
                    row[f"{c}_calls"] = " | ".join((res.get(g) or {}).get("calls") or [])
            if any(row.get(f"{c}=D") == "≠" for c in cols):
                row["dragen_missing_sites"] = " | ".join(((dragen or {}).get(g) or {}).get("calls") or [])
            if g == "MT-RNR1" and str(row[DRAGEN]).strip().lower() not in ("", "—", "reference", "reference/reference"):
                mt["dragen_nonref"] += 1
            per_gene.append(row)

    rep = out / "report"
    cols_all = names + [PUBLISHED]
    fields = ["sample", "gene", DRAGEN]
    for c in cols_all:
        fields += [c, f"{c}=D"]
    fields += [f"{c}_calls" for c in cols_all] + ["dragen_missing_sites", "mtrn1_mpileup"]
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
            n = t["equal"] + t["phase"] + t["diff"]
            summary_rows.append({"column": c, "gene": g, "compared": n, "equal": t["equal"], "phase": t["phase"],
                                 "diff": t["diff"], "uncomparable": t["uncomparable"],
                                 "not_comparable": t["na"], "no_result": t["no_result"],
                                 "concordance": f"{(t['equal'] + t['phase']) / n:.4f}" if n else ""})
    write_tsv(rep / "summary.tsv", summary_rows,
              ["column", "gene", "compared", "equal", "phase", "diff", "uncomparable", "not_comparable",
               "no_result", "concordance"])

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
    times = process_times(out)
    write_tsv(rep / "process_time.tsv", times,
              ["process", "tasks", "median_min", "max_min", "cpus", "cpu_hours", "max_rss_gb"])
    summary = {"rule": rule_name, "samples": len(samples), "results": dict(have),
               "failed_samples": len(failed),
               "variants": {v["name"]: rr.describe(v) for v in variants},
               "mnp_samples": dict(mnp_samples),
               "mtrn1": dict(mt),
               "filter_changes": dict(Counter(c["variant"] for c in changes)),
               "concordance": {r["column"] + "|" + r["gene"]: r for r in summary_rows},
               "transitions": trans_rows,
               "process_time": times}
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
            ok = r["equal"] + r["phase"]
            cells.append(f"{ok}/{r['compared']}" + (f" {100 * ok / r['compared']:.1f}%" if r["compared"] else ""))
        print(f"{g:8s} " + " ".join(f"{x:>{width}s}" for x in cells))
    print("（格式：一致數/可比較數，一致含「相位相容」；無結果、無法比對另見 summary.tsv）")
    odd = [(c, g, by[(c, g)]) for c in shown for g in cpm.GENES
           if by[(c, g)]["phase"] or by[(c, g)]["uncomparable"]]
    if odd:
        print("相位相容／無法比對：" + "，".join(
            f"{c} {g} ≈{r['phase']}/?{r['uncomparable']}" for c, g, r in odd if c == shown[0]))
    mt = summary.get("mtrn1") or {}
    if mt:
        print(f"MT-RNR1 mpileup（PGX_MTRN1，BAM）：有結果 {mt.get('mpileup', 0)} 例，"
              f"三個位點有非 ref 呼叫 {mt.get('mpileup_carrier', 0)} 例；DRAGEN 非 Reference {mt.get('dragen_nonref', 0)} 例")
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
    if summary.get("process_time"):
        print()
        print("===== 各 process 實際執行時間（不含沿用 cache 的 task）=====")
        print(f"{'process':28s} {'tasks':>6s} {'中位數分':>8s} {'最長分':>8s} {'cpus':>5s} {'CPU 小時':>9s} {'RSS GB':>7s}")
        for t in summary["process_time"]:
            print(f"{t['process'][:28]:28s} {t['tasks']:6d} {t['median_min']:8.1f} {t['max_min']:8.1f} "
                  f"{t['cpus']:5d} {t['cpu_hours']:9.1f} {t['max_rss_gb']:7.1f}")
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
    ap.add_argument("--backend", help="NGS-UI backend 目錄（比對規則；預設 ./backend 或本腳本所在 repo）")
    ap.add_argument("--resource", action="append",
                    help="覆寫 process 資源，例：PGX_OPTITYPE:cpus=4,memory=16GB,maxForks=6（可重複）")
    ap.add_argument("--reuse-optitype", action="store_true",
                    help="HLA 沿用已發布 07_pgx 的 OptiType 結果（沒有的才跑 OptiType）")
    ap.add_argument("--skip-optitype", action="store_true",
                    help="不跑 OptiType（--run_pgx_hla false），HLA-A／HLA-B 沒有結果；其他基因照常")
    ap.add_argument("--keep-work", action="store_true", help="每批完成後保留 Nextflow work")
    ap.add_argument("--dry-run", action="store_true", help="只產生程式，不執行")
    ap.add_argument("--report-only", action="store_true", help="不執行，只用既有結果出報告")
    args = ap.parse_args(argv)
    if args.skip_optitype and args.reuse_optitype:
        ap.error("--skip-optitype 與 --reuse-optitype 不能同時使用")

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
            build_report(samples, variants, out, base_names, args.backend)
            return 1
    build_report(samples, variants, out, base_names, args.backend)
    return 0


if __name__ == "__main__":
    sys.exit(main())
