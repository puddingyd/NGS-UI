#!/usr/bin/env python3
"""Read-only inventory of DRAGEN WGS cases for the PGx re-calling comparison.

For every ``<root>/<run>/vcf.gz/<ID>.hard-filtered.vcf.gz`` it checks the
files the in-house PGX_ANNOTATE needs (BAM + BAI, hard-filtered VCF + TBI),
the DRAGEN ``targeted.json`` (star allele calls to compare against) and the
DRAGEN hard-filtered gVCF (+ index).  It also reads each gVCF header (DRAGEN
version and FILTER definitions, which decide the hard-filter thresholds) and
the small targeted.json (sample, build, star allele database).  Tertiary
output is checked for an already published ``07_pgx`` of the same source ID.

Standard library only.  Nothing under the scanned roots is written.

Outputs (``--out``, default ``/tmp/pgx_inventory_<time>``):
  cases.tsv      one row per (run, sample) with every file / header field
  samples.tsv    one row per sample ID, the run chosen for re-calling and why
  recall.tsv     ready-to-run list (sample, run, bam, vcf, targeted, gvcf)
  summary.json   all counts printed on the terminal
"""
import argparse
import csv
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
import gzip
import json
import os
from pathlib import Path
import re
import sys

VCF_SUFFIX = ".hard-filtered.vcf.gz"
DEFAULT_ROOTS = ("/datalake_Raw/datalake_Raw/Novaseq", "/home/datalake_Raw/Novaseq")
DEFAULT_TERTIARY = ("/datalake_Intermediate/pipeline/tertiary_output",
                    "/home/datalake_Intermediate/pipeline/tertiary_output")
PGX_GENES = ("ABCG2", "CACNA1S", "CFTR", "CYP2B6", "CYP2C19", "CYP2C9", "CYP2D6",
             "CYP3A4", "CYP3A5", "CYP4F2", "DPYD", "G6PD", "HLA-A", "HLA-B", "MT-RNR1",
             "NAT2", "NUDT15", "RYR1", "SLCO1B1", "TPMT", "UGT1A1", "VKORC1")
HEADER_MAX_LINES = 20000


def first_dir(paths):
    for p in paths:
        if p and Path(p).is_dir():
            return Path(p)
    return None


def first_file(paths):
    for p in paths:
        if p.is_file():
            return p
    return None


def index_of(path):
    if path is None:
        return None
    return first_file([Path(str(path) + ".tbi"), Path(str(path) + ".csi")])


def bai_of(bam):
    if bam is None:
        return None
    return first_file([Path(str(bam) + ".bai"), Path(str(bam)[:-4] + ".bai")])


def prefix_of(sid):
    m = re.match(r"^(\d{2}[A-Za-z]+)", sid)
    if m:
        return m.group(1).upper()
    m = re.match(r"^([A-Za-z]+)", sid)
    return m.group(1).upper() if m else "OTHER"


def run_date(run):
    m = re.match(r"^(\d{8}|\d{6})", run)
    if not m:
        return ""
    d = m.group(1)
    return d if len(d) == 8 else "20" + d


def gvcf_header(path):
    """DRAGEN version, FILTER IDs and sample column from a gVCF header."""
    out = {"dragen_version": "", "filters": "", "header_sample": "", "header_error": ""}
    filters = []
    cmdline_version = ""
    try:
        with gzip.open(path, "rt", errors="replace") as fh:
            for n, line in enumerate(fh):
                if n > HEADER_MAX_LINES:
                    out["header_error"] = "header 太長"
                    break
                if line.startswith("##DRAGENVersion") and not out["dragen_version"]:
                    out["dragen_version"] = _version_of(line)
                elif line.startswith("##DRAGENCommandLine") and not cmdline_version:
                    if re.search(r"ID=dragen\b", line):
                        cmdline_version = _version_of(line)
                elif line.startswith("##FILTER=<ID="):
                    filters.append(line[len("##FILTER=<ID="):].split(",", 1)[0])
                elif line.startswith("#CHROM"):
                    cols = line.rstrip("\n").split("\t")
                    out["header_sample"] = ",".join(cols[9:])
                    break
                elif not line.startswith("#"):
                    break
    except (OSError, EOFError, ValueError) as exc:
        out["header_error"] = str(exc)[:200]
    out["filters"] = ",".join(sorted(set(filters)))
    if not out["dragen_version"]:
        out["dragen_version"] = cmdline_version
    return out


def _version_of(line):
    m = re.search(r'Version="([^"]+)"', line) or re.search(r"Version=([^,>]+)", line)
    return (m.group(1) if m else line.split("=", 1)[1]).strip()[:120]


def prefix_matches(sid, wanted):
    """`26T` matches the ID group exactly (26T00001, not 26TC0001);
    a longer value such as `26T01` is a plain startswith."""
    group = prefix_of(sid)
    up = sid.upper()
    for w in wanted:
        if re.fullmatch(r"\d{2}[A-Z]+", w):
            if group == w:
                return True
        elif up.startswith(w):
            return True
    return False


def targeted_info(path, sid):
    out = {"targeted_sample_ok": "", "targeted_build": "", "star_db": "",
           "targeted_pgx_genes": "", "targeted_error": ""}
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        out["targeted_error"] = str(exc)[:200]
        return out
    if not isinstance(data, dict):
        out["targeted_error"] = "不是 JSON 物件"
        return out
    out["targeted_sample_ok"] = "yes" if data.get("sampleId") == sid else "no:" + str(data.get("sampleId"))
    out["targeted_build"] = str(data.get("genomeBuild") or "")
    genes = set()
    for item in data.get("locusAnnotations") or []:
        if isinstance(item, dict) and item.get("gene"):
            genes.add(item["gene"])
            if not out["star_db"] and item.get("starAlleleDatabaseSource"):
                out["star_db"] = str(item["starAlleleDatabaseSource"])
    for key in ("cyp2d6", "cyp2b6"):
        if isinstance(data.get(key), dict):
            genes.add(key.upper())
    out["targeted_pgx_genes"] = str(len(genes & set(PGX_GENES)))
    return out


def scan_runs(roots, log):
    rows, errors = [], []
    for root in roots:
        try:
            runs = sorted(os.scandir(root), key=lambda e: e.name)
        except OSError as exc:
            errors.append(f"{root}: {exc}")
            continue
        for entry in runs:
            try:
                if not entry.is_dir(follow_symlinks=False):
                    continue
            except OSError:
                continue
            run = Path(entry.path)
            vdir = run / "vcf.gz"
            try:
                names = sorted(os.listdir(vdir))
            except FileNotFoundError:
                continue
            except OSError as exc:
                errors.append(f"{vdir}: {exc}")
                continue
            for name in names:
                if not name.endswith(VCF_SUFFIX):
                    continue
                sid = name[:-len(VCF_SUFFIX)]
                if not sid or "." in sid:
                    continue
                rows.append(case_row(root, run, sid))
            log(f"  {run.name}: 累計 {len(rows)} 例")
    return rows, errors


def case_row(root, run, sid):
    vcf = run / "vcf.gz" / (sid + VCF_SUFFIX)
    gvcf = first_file([run / "vcf.gz" / f"{sid}.hard-filtered.gvcf.gz",
                       run / "gvcf.gz" / f"{sid}.hard-filtered.gvcf.gz",
                       run / "other" / sid / "germline_seq" / f"{sid}.hard-filtered.gvcf.gz"])
    targeted = first_file([run / "vcf.gz" / f"{sid}.targeted.json",
                           run / "other" / sid / "germline_seq" / f"{sid}.targeted.json"])
    bam = first_file([run / "bam" / f"{sid}.bam"])
    row = {"sample": sid, "prefix": prefix_of(sid), "run": run.name, "run_date": run_date(run.name),
           "root": str(root), "vcf": str(vcf), "vcf_index": str(index_of(vcf) or ""),
           "gvcf": str(gvcf or ""), "gvcf_index": str(index_of(gvcf) or ""),
           "targeted": str(targeted or ""), "bam": str(bam or ""), "bai": str(bai_of(bam) or "")}
    row["recall_ready"] = "yes" if all(row[k] for k in ("vcf_index", "bam", "bai", "targeted")) else "no"
    row["missing"] = ",".join(k for k in ("vcf_index", "bam", "bai", "targeted", "gvcf", "gvcf_index")
                              if not row[k])
    return row


def enrich(row, read_headers):
    if row["targeted"]:
        row.update(targeted_info(Path(row["targeted"]), row["sample"]))
    if read_headers and row["gvcf"]:
        row.update(gvcf_header(Path(row["gvcf"])))
    return row


def tertiary_index(root):
    """source_sample_id -> list of (ui_id, pipeline_type, has_07_pgx)."""
    out = defaultdict(list)
    if root is None:
        return out
    try:
        entries = list(os.scandir(root))
    except OSError:
        return out
    for entry in entries:
        if entry.name.startswith((".", "_")) or not entry.is_dir(follow_symlinks=False):
            continue
        sdir = Path(entry.path)
        post = sdir / "08_postprocessing"
        meta = {}
        for name in (f"{entry.name}.pipeline_source.json", "pipeline_source.json"):
            try:
                meta = json.loads((post / name).read_text(encoding="utf-8"))
                break
            except (OSError, ValueError):
                continue
        if not isinstance(meta, dict):
            meta = {}
        source = str(meta.get("source_sample_id") or re.sub(r"-(dragen|nckuh|inhouse)$", "", entry.name))
        ptype = str(meta.get("pipeline_type") or ("dragen" if entry.name.endswith("-dragen") else ""))
        pgx = sdir / "07_pgx"
        has_pgx = pgx.is_dir() and any(n.endswith("pharmcat.report.json") for n in os.listdir(pgx))
        out[source].append((entry.name, ptype, has_pgx))
    return out


def choose(rows):
    """Pick one run per sample ID: ready first, then newest run date, then run name."""
    ready = [r for r in rows if r["recall_ready"] == "yes"]
    pool = ready or rows
    pool = sorted(pool, key=lambda r: (r["run_date"], r["run"]), reverse=True)
    best = pool[0]
    if len(rows) == 1:
        why = "single"
    elif len(ready) > 1 and (not best["run_date"] or best["run_date"] == pool[1]["run_date"]):
        why = "multi_run_check"
    else:
        why = "newest_run" if ready else "none_ready"
    return best, why


def write_tsv(path, rows, fields):
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", action="append", help="DRAGEN run 根目錄（可重複）；預設 Novaseq")
    ap.add_argument("--tertiary-root", default=None)
    ap.add_argument("--prefix", action="append", help="只列這些 ID 開頭；26T 只比對 ID 開頭的英文字（不含 26TC），26T01 這種較長的值照字首比對")
    ap.add_argument("--no-headers", action="store_true", help="不讀 gVCF 表頭（較快）")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--out", default=None)
    args = ap.parse_args(argv)

    roots = [Path(r) for r in args.root] if args.root else [first_dir(DEFAULT_ROOTS)]
    roots = [r for r in roots if r]
    if not roots:
        print("找不到 DRAGEN run 根目錄，請用 --root 指定", file=sys.stderr)
        return 1
    troot = first_dir([args.tertiary_root] if args.tertiary_root else DEFAULT_TERTIARY)
    out = Path(args.out or f"/tmp/pgx_inventory_{datetime.now():%Y%m%d_%H%M%S}")
    for r in roots:
        try:
            out.resolve().relative_to(r.resolve())
            print("--out 不能在掃描的根目錄內", file=sys.stderr)
            return 1
        except ValueError:
            pass
    out.mkdir(parents=True, exist_ok=True)

    log = lambda msg: print(msg, file=sys.stderr, flush=True)
    log("掃描 " + ", ".join(map(str, roots)))
    rows, errors = scan_runs(roots, log)
    if args.prefix:
        wanted = tuple(p.upper() for p in args.prefix)
        rows = [r for r in rows if prefix_matches(r["sample"], wanted)]
    log(f"讀取 targeted.json{'' if args.no_headers else '與 gVCF 表頭'}（{len(rows)} 例）…")
    with ThreadPoolExecutor(max_workers=max(1, args.workers)) as pool:
        rows = list(pool.map(lambda r: enrich(r, not args.no_headers), rows))

    tert = tertiary_index(troot)
    for r in rows:
        hits = tert.get(r["sample"], [])
        dragen = [h for h in hits if h[1] == "dragen"]
        r["tertiary_dragen"] = ",".join(h[0] for h in dragen)
        r["published_07_pgx"] = "yes" if any(h[2] for h in dragen) else "no"
        r["tertiary_other"] = ",".join(h[0] for h in hits if h[1] != "dragen")

    by_sample = defaultdict(list)
    for r in rows:
        by_sample[r["sample"]].append(r)
    samples = []
    for sid in sorted(by_sample):
        best, why = choose(by_sample[sid])
        samples.append({**best, "runs": len(by_sample[sid]), "choice": why,
                        "all_runs": ",".join(sorted(x["run"] for x in by_sample[sid]))})

    case_fields = ["sample", "prefix", "run", "run_date", "recall_ready", "missing",
                   "published_07_pgx", "tertiary_dragen", "tertiary_other",
                   "targeted_sample_ok", "targeted_build", "star_db", "targeted_pgx_genes",
                   "targeted_error", "dragen_version", "filters", "header_sample", "header_error",
                   "vcf", "vcf_index", "bam", "bai", "targeted", "gvcf", "gvcf_index", "root"]
    write_tsv(out / "cases.tsv", rows, case_fields)
    write_tsv(out / "samples.tsv", samples, ["sample", "prefix", "runs", "choice", "run", "all_runs"]
              + case_fields[4:])
    recall = [s for s in samples if s["recall_ready"] == "yes"
              and s["targeted_sample_ok"] == "yes" and s["choice"] != "multi_run_check"]
    write_tsv(out / "recall.tsv", recall, ["sample", "run", "bam", "bai", "vcf", "vcf_index",
                                           "targeted", "gvcf", "gvcf_index", "dragen_version"])

    def cnt(items, key):
        return dict(Counter(r.get(key) or "—" for r in items).most_common())

    ready = [s for s in samples if s["recall_ready"] == "yes"]
    summary = {
        "roots": [str(r) for r in roots], "tertiary_root": str(troot or ""),
        "scan_errors": errors, "case_rows": len(rows), "sample_ids": len(samples),
        "sample_ids_in_multiple_runs": sum(s["runs"] > 1 for s in samples),
        "multi_run_needs_check": sum(s["choice"] == "multi_run_check" for s in samples),
        "by_prefix": cnt(samples, "prefix"),
        "have": {k: sum(bool(s[k]) for s in samples)
                 for k in ("bam", "bai", "vcf_index", "targeted", "gvcf", "gvcf_index")},
        "recall_ready": len(ready), "recall_list": len(recall),
        "recall_ready_by_prefix": cnt(ready, "prefix"),
        "missing_patterns": cnt([s for s in samples if s["recall_ready"] != "yes"], "missing"),
        "targeted_sample_mismatch": sum(s["targeted_sample_ok"].startswith("no") for s in samples),
        "targeted_errors": sum(bool(s.get("targeted_error")) for s in samples),
        "published_07_pgx": sum(s["published_07_pgx"] == "yes" for s in samples),
        "tertiary_dragen_registered": sum(bool(s["tertiary_dragen"]) for s in samples),
        "star_db": cnt([s for s in samples if s["targeted"]], "star_db"),
        "targeted_build": cnt([s for s in samples if s["targeted"]], "targeted_build"),
        "dragen_version": cnt([s for s in samples if s["gvcf"]], "dragen_version"),
        "gvcf_filters": cnt([s for s in samples if s["gvcf"]], "filters"),
        "header_errors": sum(bool(s.get("header_error")) for s in samples),
        "runs": len({r["run"] for r in rows}),
    }
    (out / "summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n")

    p = print
    p(f"根目錄：{', '.join(summary['roots'])}")
    p(f"run 資料夾 {summary['runs']} 個；DRAGEN 個案列 {len(rows)}；不重複檢體 ID {len(samples)}")
    p(f"同一 ID 出現在多個 run：{summary['sample_ids_in_multiple_runs']}"
      f"（其中無法依 run 日期選定、需人工確認 {summary['multi_run_needs_check']}）")
    p("依 ID 開頭：" + ", ".join(f"{k} {v}" for k, v in summary["by_prefix"].items()))
    h = summary["have"]
    p(f"有 BAM {h['bam']}（BAI {h['bai']}）／VCF 索引 {h['vcf_index']}／targeted.json {h['targeted']}"
      f"／gVCF {h['gvcf']}（索引 {h['gvcf_index']}）")
    p(f"可重跑 PGx（BAM＋BAI＋VCF 索引＋targeted.json）：{summary['recall_ready']}；"
      f"寫入 recall.tsv：{summary['recall_list']}")
    p("可重跑依 ID 開頭：" + ", ".join(f"{k} {v}" for k, v in summary["recall_ready_by_prefix"].items()))
    if summary["missing_patterns"]:
        p("不能重跑的缺檔組合：" + "; ".join(f"{k} {v}" for k, v in list(summary["missing_patterns"].items())[:8]))
    p(f"已登錄三級（DRAGEN）{summary['tertiary_dragen_registered']}；其中已有 07_pgx {summary['published_07_pgx']}")
    p(f"targeted.json 樣本不符 {summary['targeted_sample_mismatch']}、讀取錯誤 {summary['targeted_errors']}")
    p("star allele 資料庫：" + "; ".join(f"{k} {v}" for k, v in summary["star_db"].items()))
    if not args.no_headers:
        p("DRAGEN 版本（gVCF 表頭）：" + "; ".join(f"{k} {v}" for k, v in summary["dragen_version"].items()))
        p("gVCF FILTER 組合：" + "; ".join(f"{k} {v}" for k, v in list(summary["gvcf_filters"].items())[:6]))
        if summary["header_errors"]:
            p(f"gVCF 表頭讀取錯誤 {summary['header_errors']}")
    if errors:
        p(f"掃描錯誤 {len(errors)}（見 summary.json）")
    p(f"輸出：{out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
