#!/usr/bin/env python3
"""Re-run the whole PGx part of the tertiary Nextflow pipeline for one DRAGEN
sample, once per variant of PGX_GVCF, and compare the results (read-only).

The production code is copied, never edited. For each variant the copy of
modules/pgx_annotation.nf is changed only inside PGX_GVCF:

  * --max-mnp-distance N         (production uses 1)
  * an optional genotype-quality filter after the QUAL=inf fix: non-ref calls
    with GQ < gq or DP < dp become 0/0 (as=ref, like the DRAGEN star allele
    caller) or ./. (as=nocall); see pgx_quality_filter.awk
  * PGX_GVCF also publishes its VCF (and the list of rewritten calls)

Everything else is the production workflow PGX_ANNOTATE, run with the
production config and profile: StellarPGx (CYP2D6), HLA extract + OptiType,
PGX_MTRN1, PGX_PHARMCAT, PGX_PARSE and PGX_DRAGEN_CONCORDANCE. The inputs
are the ones main_tertiary.nf would pass for a DRAGEN WGS sample: the DRAGEN
BAM, the hard-filtered VCF (only staged; PGX_GVCF calls from the BAM), the
published 04_mito/{ID}.mito.tsv and the DRAGEN targeted.json.

All variants run from one launch directory with -resume, so the steps the
variants do not change (StellarPGx, OptiType, MT-RNR1) run once and are reused.
Output goes to --out (default /tmp/pgx_nf/{ID}); nothing under the sample,
run or pipeline directories is written.

Variant syntax: NAME:mnp=1,gq=20,dp=10,flt=1,as=ref  (gq/dp 0 = not checked;
flt=1 also rewrites non-ref calls whose FILTER is not PASS, e.g. LowQual).
"""
from __future__ import annotations

import argparse
import base64
import gzip
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import compare_pgx_methods as cpm  # noqa: E402

HERE = Path(__file__).resolve().parent
FILTER_AWK = HERE / "pgx_quality_filter.awk"
CODE_DIRS = ("/home/pipeline/tertiary_code", "/datalake_Intermediate/pipeline/tertiary_code")
ENV_SCRIPTS = ("/home/pipeline/pipeline_code/NGS2ndAnalysis_env.sh",
               "/datalake_Intermediate/pipeline/pipeline_code/NGS2ndAnalysis_env.sh")
DATALAKE_MOUNTS = ("/datalake_Intermediate", "/datalake_Raw")
DEFAULT_VARIANTS = ("prod:mnp=1", "gq20:mnp=1,gq=20", "m0:mnp=0",
                    "m0_gq20:mnp=0,gq=20", "m0_gq20_dp10:mnp=0,gq=20,dp=10")
PUBLISHED = "已發布"
FILES = ("pgx.tsv", "outside_calls.tsv", "stellarpgx.tsv", "optitype.tsv")

PGX_ONLY_NF = """\
// NGS-UI PGx comparison: run only the production PGX_ANNOTATE workflow.
nextflow.enable.dsl = 2

include { PGX_ANNOTATE } from './modules/pgx_annotation.nf'

workflow {
    def sid = params.pgx_sample
    def wgs_ch = Channel.of(tuple(sid, params.pgx_pipeline_type,
        file(params.pgx_snv_vcf, checkIfExists: true), file(params.pgx_snv_tbi, checkIfExists: true),
        file(params.pgx_bam, checkIfExists: true), file(params.pgx_bai, checkIfExists: true)))
    def mito_ch = params.pgx_mito_tsv
        ? Channel.of(tuple(sid, file(params.pgx_mito_tsv, checkIfExists: true)))
        : Channel.empty()
    def targeted_ch = params.pgx_targeted
        ? Channel.of(tuple(sid, file(params.pgx_targeted, checkIfExists: true)))
        : Channel.empty()
    PGX_ANNOTATE(wgs_ch, Channel.empty(), mito_ch, targeted_ch)
}
"""


class PatchError(RuntimeError):
    pass


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


# ------------------------------------------------------------- variants ----
def parse_variant(spec):
    name, _, rest = spec.partition(":")
    if not re.fullmatch(r"[A-Za-z0-9_.-]{1,40}", name):
        raise ValueError(f"變體名稱不合法：{name!r}")
    v = {"name": name, "mnp": 1, "gq": 0, "dp": 0, "flt": 0, "as": "ref"}
    for item in filter(None, (x.strip() for x in rest.split(","))):
        key, _, value = item.partition("=")
        if key in ("mnp", "gq", "dp", "flt"):
            if not value.isdigit():
                raise ValueError(f"{spec}：{key} 要是非負整數")
            v[key] = int(value)
        elif key == "as" and value in ("ref", "nocall"):
            v["as"] = value
        else:
            raise ValueError(f"{spec}：不認得 {item!r}（可用 mnp、gq、dp、flt=1、as=ref|nocall）")
    if v["flt"] > 1:
        raise ValueError(f"{spec}：flt 只能是 0 或 1")
    return v


def describe(v):
    text = f"--max-mnp-distance {v['mnp']}"
    rules = (([f"GQ<{v['gq']}"] if v["gq"] else []) + ([f"DP<{v['dp']}"] if v["dp"] else [])
             + (["FILTER 非 PASS"] if v.get("flt") else []))
    if rules:
        text += f"；非 ref 呼叫 {' 或 '.join(rules)} 改成 {'0/0' if v['as'] == 'ref' else './.'}"
    else:
        text += "；不過濾"
    return text


def _once(text, old, new, what):
    n = text.count(old)
    if n != 1:
        raise PatchError(f"PGX_GVCF 裡「{what}」出現 {n} 次（預期 1 次），正式程式可能改過，請更新本腳本")
    return text.replace(old, new)


def patch_module(text, v):
    """Return pgx_annotation.nf with PGX_GVCF changed for variant v."""
    head = "process PGX_GVCF {"
    if text.count(head) != 1:
        raise PatchError("找不到唯一的 process PGX_GVCF")
    start = text.index(head)
    m = re.compile(r"\n(?:process|workflow)\s+\w+").search(text, start + len(head))
    end = m.start() if m else len(text)
    block = text[start:end]

    block = _once(block, "\n    containerOptions",
                  "\n    publishDir \"${params.out_dir}/${sample_id}/pgx_gvcf\", mode: 'copy'\n"
                  "\n    containerOptions", "containerOptions")
    block = _once(block, "emit: gvcf_ch",
                  "emit: gvcf_ch\n    path(\"${sample_id}.pgx_filter_changes.tsv\"), optional: true, "
                  "emit: filter_changes_ch", "emit: gvcf_ch")
    block, n = re.subn(r"--max-mnp-distance\s+\d+", f"--max-mnp-distance {v['mnp']}", block)
    if n != 1:
        raise PatchError(f"PGX_GVCF 裡 --max-mnp-distance 出現 {n} 次（預期 1 次）")
    if v["gq"] or v["dp"] or v.get("flt"):
        b64 = base64.b64encode(FILTER_AWK.read_bytes()).decode()
        view = "    bcftools view ${sample_id}.raw.vcf.gz"
        block = _once(block, view, f"    echo {b64} | base64 -d > pgx_quality_filter.awk\n{view}",
                      "bcftools view ${sample_id}.raw.vcf.gz")
        m = list(re.finditer(r"\n([ \t]*)\| bgzip -c > \$\{sample_id\}\.pharmcat\.vcf\.gz", block))
        if len(m) != 1:
            raise PatchError(f"PGX_GVCF 裡「| bgzip -c > ${{sample_id}}.pharmcat.vcf.gz」出現 {len(m)} 次")
        indent = m[0].group(1)
        line = (f"\n{indent}| awk -v min_gq={v['gq']} -v min_dp={v['dp']} -v use_filter={v.get('flt', 0)} "
                f"-v mode={v['as']} "
                f"-v changes=${{sample_id}}.pgx_filter_changes.tsv -f pgx_quality_filter.awk \\")
        block = block[:m[0].start()] + line + block[m[0].start():]
    return text[:start] + block + text[end:]


# ---------------------------------------------------------- Nextflow -------
def _groovy(value):
    return "'" + str(value).replace("\\", "\\\\").replace("'", "\\'") + "'"


def wrapper_config(source, root, profile):
    """Include the production config; add bind mounts, no reports."""
    binds = [str(root)] + [m for m in DATALAKE_MOUNTS if os.path.isdir(m) and os.listdir(m)]
    lines = []
    for path in binds:
        bind = _groovy(f"--bind {path}:{path}")
        token = _groovy(f" {path} ")
        for engine in ("singularity", "apptainer"):
            cur = f'({engine}.runOptions ?: "")'
            bound = f"(' ' + {cur}.replace(',', ' ').replace(':', ' ') + ' ').contains({token})"
            lines.append(f"{engine}.runOptions = {bound} ? {engine}.runOptions : ({cur} + ' ' + {bind}).trim()")
    body = "\n".join(lines)
    off = "\n".join(f"{k}.enabled = false" for k in ("report", "timeline", "trace", "dag"))
    return (f"// NGS-UI PGx comparison: production config + bind mounts.\n"
            f"includeConfig {_groovy(Path(source).resolve())}\n{body}\n{off}\ncleanup = false\n"
            f"profiles {{\n  {profile} {{\n{body}\n  }}\n}}\n")


def run_variant(v, *, code, wrapper, params_file, out, profile, env_script, nextflow, dry_run):
    cmd = [nextflow, "-c", str(wrapper), "run", str(code / "pgx_only.nf"), "-profile", profile,
           "-work-dir", str(out / "work"), "-params-file", str(params_file),
           "-ansi-log", "false", "-resume"]
    env = (f"if [ -f {shlex.quote(env_script)} ]; then source {shlex.quote(env_script)}; fi; "
           if env_script else "")
    shell = f"umask 0002; {env}exec {shlex.join(cmd)}"
    launch = out / "launch"
    launch.mkdir(parents=True, exist_ok=True)
    log(f"[{v['name']}] cd {launch} && bash -lc {shlex.quote(shell)}")
    if dry_run:
        return None
    logfile = out / "logs" / f"{v['name']}.log"
    logfile.parent.mkdir(parents=True, exist_ok=True)
    started = time.monotonic()
    with open(logfile, "w") as fh:
        proc = subprocess.Popen(["bash", "-lc", shell], cwd=launch, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, text=True, bufsize=1)
        for line in proc.stdout:
            fh.write(line)
            print(f"  [{v['name']}] {line.rstrip()}", flush=True)
        code_ = proc.wait()
    seconds = time.monotonic() - started
    log(f"[{v['name']}] {'完成' if code_ == 0 else f'失敗（exit {code_}）'} {seconds:.0f} 秒，Log：{logfile}")
    return code_


# ------------------------------------------------------------- inputs ------
def snv_vcf_for(paths, sid):
    ui = Path(paths["ui_dir"])
    for src in sorted((ui / "08_postprocessing").glob("*pipeline_source.json")):
        vcf = json.loads(src.read_text()).get("source_vcf_path") or ""
        for cand in (vcf, vcf.replace("/home/datalake_Raw/", "/datalake_Raw/datalake_Raw/")):
            if cand and Path(cand).is_file():
                return Path(cand)
    run = Path(paths["run_dir"])
    for cand in (run / "vcf.gz" / f"{sid}.hard-filtered.vcf.gz", run / f"{sid}.hard-filtered.vcf.gz"):
        if cand.is_file():
            return cand
    hits = sorted(run.glob(f"*/{sid}.hard-filtered.vcf.gz"))
    return hits[0] if hits else None


def index_for(path):
    for suffix in (".tbi", ".csi"):
        p = Path(str(path) + suffix)
        if p.is_file():
            return p
    return None


def bai_for(bam):
    for p in (Path(str(bam) + ".bai"), Path(str(bam)[:-4] + ".bai")):
        if p.is_file():
            return p
    return None


def gvcf_filters(gvcf):
    lines = []
    try:
        with gzip.open(gvcf, "rt") as fh:
            for line in fh:
                if not line.startswith("##"):
                    break
                if line.startswith(("##FILTER", '##FORMAT=<ID=FT')):
                    lines.append(line.rstrip("\n"))
    except OSError as exc:
        lines.append(f"（讀不到：{exc}）")
    return lines


def file_diff(a, b):
    if not Path(a).is_file() or not Path(b).is_file():
        return "缺檔" if Path(a).is_file() != Path(b).is_file() else "兩邊都沒有"
    la, lb = Path(a).read_text().splitlines(), Path(b).read_text().splitlines()
    if la == lb:
        return "相同"
    diff = sum(1 for x, y in zip(la, lb) if x != y) + abs(len(la) - len(lb))
    return f"不同（{diff} 行）"


def read_changes(path):
    if not Path(path).is_file():
        return None
    rows = Path(path).read_text().splitlines()[1:]
    return [r.split("\t") for r in rows if r.strip()]


# --------------------------------------------------------------- main ------
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sample", required=True, help="DRAGEN source sample ID，例如 26T01086")
    ap.add_argument("--ui-id", help="三級輸出資料夾名稱（預設 {ID}-dragen）")
    ap.add_argument("--ui-dir")
    ap.add_argument("--run-dir", help="DRAGEN run 目錄（預設由 pipeline_source.json 推得）")
    ap.add_argument("--code-dir", help="正式三級程式目錄（預設 NGS_UI_TERTIARY_CODE_DIR 或 /home/pipeline/tertiary_code）")
    ap.add_argument("--config", help="Nextflow config（預設 code-dir/nextflow_tertiary.config）")
    ap.add_argument("--profile", help="預設 NGS_UI_TERTIARY_PROFILE；否則 /home → dgm、/datalake → dgx")
    ap.add_argument("--env-script", help="執行 Nextflow 前 source 的環境檔（預設同 NGS-UI 三級）")
    ap.add_argument("--nextflow", default="nextflow")
    ap.add_argument("--pipeline-type", default="dragen")
    ap.add_argument("--variant", action="append",
                    help="NAME:mnp=1,gq=20,dp=10,flt=1,as=ref；可重複，給了就取代預設 " + " ".join(DEFAULT_VARIANTS))
    ap.add_argument("--out")
    ap.add_argument("--force", action="store_true", help="先刪掉 --out（含 Nextflow 快取）")
    ap.add_argument("--dry-run", action="store_true", help="只產生程式與指令，不執行")
    ap.add_argument("--report-only", action="store_true", help="不執行，只用 --out 內既有結果出比較表")
    args = ap.parse_args(argv)
    args.ref_dir = args.sif_dir = args.positions = None

    sid = args.sample
    variants = [parse_variant(s) for s in (args.variant or DEFAULT_VARIANTS)]
    if len({v["name"] for v in variants}) != len(variants):
        raise SystemExit("變體名稱重複")
    code_dir = Path(args.code_dir or os.environ.get("NGS_UI_TERTIARY_CODE_DIR")
                    or next((d for d in CODE_DIRS if Path(d).is_dir()), CODE_DIRS[0]))
    config = Path(args.config or code_dir / "nextflow_tertiary.config")
    profile = args.profile or os.environ.get("NGS_UI_TERTIARY_PROFILE") or (
        "dgx" if str(code_dir).startswith("/datalake") else "dgm")
    env_script = args.env_script if args.env_script is not None else (
        os.environ.get("NGS_UI_TERTIARY_ENV_SCRIPT")
        or next((e for e in ENV_SCRIPTS if Path(e).is_file()), ""))
    out = Path(args.out or f"/tmp/pgx_nf/{sid}").resolve()
    if args.force and not args.report_only:
        shutil.rmtree(out, ignore_errors=True)
    out.mkdir(parents=True, exist_ok=True)

    paths = cpm.find_inputs(args)
    bam = Path(paths["bam"])
    inputs = {
        "bam": bam, "bai": bai_for(bam), "snv_vcf": snv_vcf_for(paths, sid),
        "targeted": paths["targeted"], "gvcf": paths["gvcf"],
        "mito_tsv": Path(paths["ui_dir"]) / "04_mito" / f"{sid}.mito.tsv",
        "module": code_dir / "modules" / "pgx_annotation.nf", "config": config,
    }
    inputs["snv_tbi"] = index_for(inputs["snv_vcf"]) if inputs["snv_vcf"] else None
    for k, p in inputs.items():
        log(f"{k:9s} {p}{'' if p and Path(p).exists() else '  ← 不存在'}")
    log(f"profile   {profile}；env {env_script or '（不 source）'}")
    need = ("bam", "bai", "snv_vcf", "snv_tbi", "module", "config")
    missing = [k for k in need if not inputs[k] or not Path(inputs[k]).exists()]
    if missing and not args.report_only:
        raise SystemExit("缺少輸入：" + ", ".join(missing))

    params = {
        "out_dir": None, "pgx_sample": sid, "pgx_pipeline_type": args.pipeline_type,
        "pgx_bam": str(inputs["bam"]), "pgx_bai": str(inputs["bai"]),
        "pgx_snv_vcf": str(inputs["snv_vcf"]), "pgx_snv_tbi": str(inputs["snv_tbi"]),
        "pgx_mito_tsv": str(inputs["mito_tsv"]) if inputs["mito_tsv"].is_file() else "",
        "pgx_targeted": str(inputs["targeted"]) if Path(inputs["targeted"]).is_file() else "",
    }
    status = {}
    if not args.report_only:
        if shutil.which(args.nextflow) is None and not env_script and not args.dry_run:
            raise SystemExit(f"找不到 {args.nextflow}，請用 --nextflow 或 --env-script")
        module = inputs["module"].read_text()
        wrapper = out / "pgx_compare.config"
        wrapper.write_text(wrapper_config(config, out, profile))
        for v in variants:
            code = out / "code" / v["name"]
            (code / "modules").mkdir(parents=True, exist_ok=True)
            (code / "modules" / "pgx_annotation.nf").write_text(patch_module(module, v))
            (code / "pgx_only.nf").write_text(PGX_ONLY_NF)
            p = dict(params, out_dir=str(out / "runs" / v["name"]))
            params_file = code / "params.json"
            params_file.write_text(json.dumps(p, indent=2, ensure_ascii=False) + "\n")
            log(f"[{v['name']}] {describe(v)}")
            status[v["name"]] = run_variant(v, code=code, wrapper=wrapper, params_file=params_file, out=out,
                                            profile=profile, env_script=env_script, nextflow=args.nextflow,
                                            dry_run=args.dry_run)
        if args.dry_run:
            log(f"已產生 {out}/code 與 {out}/pgx_compare.config（--dry-run 未執行）")
            return 0
    report(sid, variants, status, paths, inputs, out)
    return 0 if all(s in (0, None) for s in status.values()) else 1


def duplicate_records(vcf):
    """CHROM:POS REF>ALT of records that appear more than once."""
    seen, dups = {}, []
    with cpm._open(vcf) as fin:
        for line in fin:
            if line.startswith("#"):
                continue
            f = line.split("\t", 6)
            if len(f) < 6:
                continue
            key = (f[0], f[1], f[3], f[4])
            seen[key] = seen.get(key, 0) + 1
            if seen[key] == 2:
                dups.append(f"{f[0]}:{f[1]} {f[3]}>{f[4]} QUAL={f[5]}")
    return dups


def report(sid, variants, status, paths, inputs, out):
    pub_dir = Path(paths["ui_dir"]) / "07_pgx"
    run_dir = {v["name"]: out / "runs" / v["name"] / sid for v in variants}
    results, available = {}, []

    def collect(label, pgx_dir):
        rep = pgx_dir / f"{sid}.pharmcat.report.json"
        if not rep.is_file():
            return False
        genes = cpm.pharmcat_genes(rep)
        tsv = cpm.pgx_tsv_genes(pgx_dir / f"{sid}.pgx.tsv")
        if "MT-RNR1" in tsv:
            genes["MT-RNR1"] = tsv["MT-RNR1"]
        results[label] = genes
        return True

    collect(PUBLISHED, pub_dir)
    for v in variants:
        if collect(v["name"], run_dir[v["name"]] / "07_pgx"):
            available.append(v["name"])
    results["C_dragen"] = cpm.dragen_genes(inputs["targeted"]) if Path(inputs["targeted"]).is_file() else {}

    print()
    print(f"===== {sid}：DRAGEN gVCF 的 FILTER 定義（DRAGEN star allele caller 把非 PASS 當 ref）=====")
    for line in gvcf_filters(inputs["gvcf"]):
        print(f"  {line}")
    print()
    print("===== 各變體 =====")
    for v in variants:
        st = status.get(v["name"])
        state = "有結果" if v["name"] in available else ("失敗" if st not in (0, None) else "沒有結果")
        print(f"  {v['name']:14s} {describe(v)}  [{state}]")
    if "prod" in available:
        print()
        print(f"===== prod（未改的正式程式）與{PUBLISHED}結果比對：重跑是否重現正式輸出 =====")
        for name in FILES:
            print(f"  {name:18s} {file_diff(pub_dir / f'{sid}.{name}', run_dir['prod'] / '07_pgx' / f'{sid}.{name}')}")

    canon, rule_name = cpm.comparer()
    cols = list(results)
    rows = []
    for g in cpm.GENES:
        labels = {c: (results[c].get(g) or {}).get("labels") or [] for c in cols}
        row = {"gene": g, "source": cpm.OUTSIDE.get(g, "PharmCAT VCF" if g != "MT-RNR1" else "pgx.tsv")}
        for c in cols:
            row[c] = "; ".join(labels[c]) or "—"
            if c != "C_dragen":
                s = cpm.same(canon, g, labels[c], labels["C_dragen"])
                row[f"{c}=C"] = "" if s is None else ("=" if s else "≠")
                if c != PUBLISHED and PUBLISHED in results:
                    row[f"{c}=P"] = "" if row[c] == ("; ".join(labels[PUBLISHED]) or "—") else "≠"
        rows.append(row)
    header = ["gene", "source", *cols, *[f"{c}=C" for c in cols if c != "C_dragen"],
              *[f"{c}=P" for c in cols if c not in ("C_dragen", PUBLISHED)]]
    with open(out / "summary.tsv", "w") as fh:
        fh.write("\t".join(header) + "\n")
        for row in rows:
            fh.write("\t".join(str(row.get(h, "")) for h in header) + "\n")

    print()
    print(f"===== {sid}：完整重跑 Nextflow PGx（比對規則：{rule_name}）=====")
    print(f"≠DRAGEN = 與 DRAGEN targeted.json 不同；≠{PUBLISHED} = 與目前已發布的 07_pgx 不同（文字比對）")
    width = 14
    cut = lambda s: s if len(s) <= width else s[:width - 1] + "…"
    print(f"{'gene':8s} {'來源':10s} " + " ".join(f"{cut(c):{width}s}" for c in cols) + f"  ≠DRAGEN / ≠{PUBLISHED}")
    for row in rows:
        dc = [k[:-2] for k in row if k.endswith("=C") and row[k] == "≠"]
        dp = [k[:-2] for k in row if k.endswith("=P") and row[k] == "≠"]
        print(f"{row['gene']:8s} {row['source'][:10]:10s} " + " ".join(f"{cut(row[c]):{width}s}" for c in cols)
              + "  " + ",".join(dc) + (" / " + ",".join(dp) if dp else ""))
    print("（完整文字見 summary.tsv）")

    print()
    for v in variants:
        gdir = run_dir[v["name"]] / "pgx_gvcf"
        ch = read_changes(gdir / f"{sid}.pgx_filter_changes.tsv")
        if ch is not None:
            print(f"===== {v['name']}：被過濾改寫的呼叫 {len(ch)} 個（CHROM POS REF ALT GT GQ DP AD FILTER → 新 GT）=====")
            for r in ch:
                print("  " + " ".join(r[:9]) + f" -> {r[9] if len(r) > 9 else '?'}")
    for v in variants:
        vcf = run_dir[v["name"]] / "pgx_gvcf" / f"{sid}.pharmcat.vcf.gz"
        if vcf.is_file():
            items = cpm.mnp_records(vcf)
            print(f"===== {v['name']}：PGX_GVCF 合併成 MNP 的紀錄 {len(items)} 個 =====")
            for x in items:
                print(f"  {x}")
    for v in variants:
        vcf = run_dir[v["name"]] / "pgx_gvcf" / f"{sid}.pharmcat.vcf.gz"
        if vcf.is_file():
            dups = duplicate_records(vcf)
            print(f"===== {v['name']}：PGX_GVCF 輸出重複的紀錄 {len(dups)} 個"
                  "（正式版 QUAL inf→99 的 awk 會把 QUAL=inf 的列印兩次）=====")
            for x in dups[:20]:
                print(f"  {x}")
            if len(dups) > 20:
                print(f"  …另 {len(dups) - 20} 個")
    diff_genes = [r["gene"] for r in rows if any(r.get(k) == "≠" for k in r if k.endswith(("=C", "=P")))]
    for g in diff_genes:
        print(f"===== {g}：各欄的非 ref 呼叫 / DRAGEN missingVariantSites =====")
        for c in cols:
            calls = (results[c].get(g) or {}).get("calls") or []
            print(f"  {c:14s} " + (" | ".join(calls) if calls else "—"))
    print()
    print(f"輸出在 {out}：summary.tsv、runs/<變體>/{sid}/07_pgx、pgx_gvcf、logs/")


if __name__ == "__main__":
    sys.exit(main())
