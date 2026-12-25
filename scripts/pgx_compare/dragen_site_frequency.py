#!/usr/bin/env python3
"""DRAGEN PGx frequencies, all cases: star alleles per gene and every PharmCAT site.

Research use (2026-12-25).  Reads, for every case of the recall list
(inventory_dragen_pgx.py, default ~/pgx_recall_26T.tsv):

* targeted.json  DRAGEN star allele caller: diplotype, phenotype per gene
                 (CYP2D6 / CYP2B6 from the top-level objects, same as
                 batch_rerun_pgx.py);
* the DRAGEN hard-filtered gVCF at the 1,206 positions PharmCAT 3.2.0 uses to
  call 22 genes (pharmcat_site_alleles.json, built from the PharmCAT
  definitions by build_pharmcat_site_alleles.py).  A record at the position
  gives the genotype; a reference block covering it counts as REF/REF; nothing
  there is "no data".  Only FILTER PASS (or ".") calls enter the frequencies;
  the others are counted separately.

Allele frequency = ALT alleles / alleles called (chrX in males counts one
allele).  Carriers = cases with at least one ALT allele.  An ALT that is not
the PharmCAT ALT (other base, different indel) is counted as "其他 ALT".

Run on the server (repo directory; does not need a git pull):

    git fetch -q origin claude/plan-ngs-ui-RQW8J && rm -rf /tmp/pgxfreq && mkdir -p /tmp/pgxfreq && \\
    git archive FETCH_HEAD scripts/pgx_compare | tar -x -C /tmp/pgxfreq && \\
    python3 /tmp/pgxfreq/scripts/pgx_compare/dragen_site_frequency.py --jobs 16

Per-case observations are kept in --out/obs/{ID}.json; a second run (or
--report-only) rebuilds the report without reading the gVCFs again.
Output --out (default /datalake_Intermediate/n102968/pgx_batch_26T/dragen_frequency):
dragen_pgx_frequency.md (no case IDs), site_frequency.tsv, star_alleles.tsv,
diplotypes.tsv, phenotypes.tsv, errors.tsv (case IDs; stays on the server).
"""
from __future__ import annotations

import argparse
import csv
import glob
import json
import os
import shutil
import subprocess
import sys
import time
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

HERE = Path(__file__).resolve().parent
SITES = HERE / "pharmcat_site_alleles.json"
OUT = "/datalake_Intermediate/n102968/pgx_batch_26T/dragen_frequency"
OBS_VERSION = "dragen-site-frequency-v1"
CONTAINER_DIRS = ["/datalake_Intermediate/pipeline/nextflow_containers",
                  "/home/pipeline/reference/hg38/ngs_ui/containers",
                  "/home/datalake_Intermediate/pipeline/nextflow_containers",
                  "/home/pipeline/nextflow_containers"]
BINDS = "/datalake_Raw,/datalake_Intermediate"
# Genes in the order of the report (CPIC level A first, as in the platform).
GENE_ORDER = ["ABCG2", "CACNA1S", "CFTR", "CYP2B6", "CYP2C19", "CYP2C9", "CYP2D6", "CYP3A4", "CYP3A5",
              "CYP4F2", "DPYD", "F2", "F5", "G6PD", "IFNL3", "NAT2", "NUDT15", "RYR1", "SLCO1B1", "TPMT",
              "UGT1A1", "VKORC1", "MT-RNR1", "HLA-A", "HLA-B"]
STATES = ("ref", "alt", "nocall", "filtered", "overlap", "nodata")


def log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", file=sys.stderr, flush=True)


def tool(name: str, sif_pattern: str) -> list[str] | None:
    path = shutil.which(name)
    if path:
        return [path]
    for d in CONTAINER_DIRS:
        hits = sorted(glob.glob(os.path.join(d, sif_pattern)))
        if hits:
            return ["apptainer", "exec", "-B", BINDS, hits[-1], name]
    return None


# ------------------------------------------------------------------ sites ----
def load_sites(path: Path) -> tuple[dict, list[dict]]:
    data = json.loads(Path(path).read_text())
    flat = []
    for gene, g in data["genes"].items():
        for s in g["sites"]:
            flat.append(dict(s, gene=gene, key=f"{s['chrom']}:{s['pos']}"))
    return data, flat


def write_regions(sites: list[dict], dst: Path) -> None:
    seen = set()
    with open(dst, "w") as fh:
        for s in sorted(sites, key=lambda x: (x["chrom"], x["pos"])):
            if s["key"] in seen:
                continue
            seen.add(s["key"])
            fh.write(f"{s['chrom']}\t{s['pos']}\t{s['pos'] + max(len(s['ref']), 1) - 1}\n")


# --------------------------------------------------------- gVCF parsing ----
def parse_record(line: str) -> dict | None:
    """One `bcftools query` line: CHROM POS REF ALT FILTER END GT."""
    f = line.rstrip("\n").split("\t")
    if len(f) < 7:
        return None
    alts = [a for a in f[3].split(",") if a and a != "."]
    pos = int(f[1])
    end = int(f[5]) if f[5] not in (".", "") else pos + len(f[2]) - 1
    return {"chrom": f[0], "pos": pos, "ref": f[2], "alts": alts, "filter": f[4], "end": end, "gt": f[6]}


def _gt_alleles(gt: str) -> list[str]:
    return [a for a in gt.replace("|", "/").split("/") if a != ""]


def classify(site: dict, records: list[dict]) -> dict:
    """Genotype of one PharmCAT site from the gVCF records overlapping it.

    Returns {"state", "alleles": [allele strings, "REF" for reference], "filter"}.
    """
    pos = site["pos"]
    here = [r for r in records if r["chrom"] == site["chrom"] and r["pos"] == pos]
    variant = [r for r in here if any(a != "<NON_REF>" for a in r["alts"])]
    rec = variant[0] if variant else (here[0] if here else None)
    if rec is None:
        span = [r for r in records if r["chrom"] == site["chrom"] and r["pos"] < pos <= r["end"]]
        if not span:
            return {"state": "nodata", "alleles": [], "filter": ""}
        rec = span[0]
        if any(a != "<NON_REF>" for a in rec["alts"]):
            # a real variant starting before the site that covers it (e.g. a deletion)
            return {"state": "overlap", "alleles": [], "filter": rec["filter"]}
    passed = rec["filter"] in ("PASS", ".", "")
    idx = _gt_alleles(rec["gt"])
    if not idx or any(i == "." for i in idx):
        return {"state": "nocall" if passed else "filtered", "alleles": [], "filter": rec["filter"]}
    alleles = []
    for i in idx:
        n = int(i)
        if n == 0:
            alleles.append("REF")
            continue
        alt = rec["alts"][n - 1] if n - 1 < len(rec["alts"]) else "?"
        if alt == "<NON_REF>":
            alt = "?"
        elif rec["ref"] != site["ref"]:
            alt = _same_ref(site["ref"], rec["ref"], alt)
        alleles.append(alt)
    state = "alt" if any(a != "REF" for a in alleles) else "ref"
    return {"state": state if passed else "filtered", "alleles": alleles, "filter": rec["filter"]}


def _same_ref(site_ref: str, rec_ref: str, alt: str) -> str:
    """Re-express ALT against the site REF when the record REF is longer (shared suffix)."""
    if rec_ref.startswith(site_ref) and alt.endswith(rec_ref[len(site_ref):]):
        trimmed = alt[: len(alt) - (len(rec_ref) - len(site_ref))]
        if trimmed:
            return trimmed
    return f"{rec_ref}>{alt}"


def observe(bcftools: list[str], gvcf: str, regions: Path, sites: list[dict]) -> dict:
    cmd = [*bcftools, "query", "-R", str(regions), "-f", "%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t%INFO/END[\t%GT]\n", gvcf]
    res = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if res.returncode:
        raise RuntimeError((res.stderr or "bcftools 失敗").strip().splitlines()[-1][:300])
    by_chrom = defaultdict(list)
    for line in res.stdout.splitlines():
        r = parse_record(line)
        if r:
            by_chrom[r["chrom"]].append(r)
    out = {}
    for s in sites:
        recs = [r for r in by_chrom.get(s["chrom"], []) if r["pos"] <= s["pos"] <= max(r["end"], r["pos"])]
        c = classify(s, recs)
        out[s["key"]] = [c["state"], ",".join(c["alleles"]), c["filter"]]
    return out


# ------------------------------------------------------- targeted.json ----
def dragen_calls(path: str) -> dict:
    data = json.loads(Path(path).read_text())
    calls = {}
    for a in data.get("locusAnnotations") or []:
        if isinstance(a, dict) and a.get("gene"):
            calls[a["gene"]] = a
    for key in ("cyp2d6", "cyp2b6"):
        if isinstance(data.get(key), dict):
            calls[key.upper()] = data[key]
    out = {}
    for gene, a in calls.items():
        out[gene] = {"genotype": str(a.get("genotype") or "").strip(),
                     "phenotype": str(a.get("phenotypeDatabaseAnnotation") or a.get("phenotype") or "").strip(),
                     "filter": str(a.get("genotypeFilter") or "").strip()}
    return {"genes": out, "database": data.get("starAlleleDatabaseSource") or "",
            "dragen": data.get("dragenVersion") or data.get("version") or ""}


def split_diplotype(genotype: str) -> list[str]:
    """Haplotypes of one DRAGEN diplotype ("*1/*2", "*10+*36/*10", "B" for a hemizygous male)."""
    return [h.strip() for h in genotype.split("/") if h.strip()]


def no_result(genotype: str) -> bool:
    g = genotype.strip().lower()
    return not g or g in {"none", "unknown", "unknown/unknown", "na", "n/a", "."} or g.startswith("no call")


# ------------------------------------------------------------- per case ----
def case_obs(row: dict, sites: list[dict], regions: Path, bcftools, cache: Path, refresh: bool) -> dict:
    path = cache / f"{row['sample']}.json"
    if path.is_file() and not refresh:
        o = json.loads(path.read_text())
        if o.get("version") == OBS_VERSION:
            return o
    o = {"version": OBS_VERSION, "sample": row["sample"], "sites": {}, "targeted": None, "errors": []}
    if row.get("targeted") and os.path.exists(row["targeted"]):
        try:
            o["targeted"] = dragen_calls(row["targeted"])
        except (OSError, ValueError) as exc:
            o["errors"].append(f"targeted: {exc}")
    else:
        o["errors"].append("targeted: 找不到檔案")
    gvcf = row.get("gvcf") or ""
    if gvcf and os.path.exists(gvcf) and bcftools:
        try:
            o["sites"] = observe(bcftools, gvcf, regions, sites)
        except RuntimeError as exc:
            o["errors"].append(f"gvcf: {exc}")
    else:
        o["errors"].append("gvcf: 找不到檔案" if bcftools else "gvcf: 找不到 bcftools")
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(o))
    tmp.replace(path)
    return o


# ---------------------------------------------------------- aggregation ----
def aggregate(obs: list[dict], sites: list[dict]) -> dict:
    site_rows = []
    for s in sites:
        state = Counter()
        alt_alleles = Counter()
        other = Counter()
        called = 0
        carriers = 0
        homo = 0
        filtered_alt = 0
        for o in obs:
            v = o["sites"].get(s["key"])
            if not v:
                continue
            st, alleles = v[0], [a for a in v[1].split(",") if a]
            state[st] += 1
            if st == "filtered" and any(a != "REF" for a in alleles):
                filtered_alt += 1
            if st not in ("ref", "alt"):
                continue
            called += len(alleles)
            nonref = [a for a in alleles if a != "REF"]
            if nonref:
                carriers += 1
                if len(nonref) == len(alleles):
                    homo += 1
            for a in nonref:
                if a in s["alts"]:
                    alt_alleles[a] += 1
                else:
                    other[a] += 1
        n_called = state["ref"] + state["alt"]
        site_rows.append({
            "gene": s["gene"], "chrom": s["chrom"], "pos": s["pos"], "rsid": s["rsid"], "hgvs": s["hgvs"],
            "ref": s["ref"], "alts": s["alts"], "alleles": s["alleles"], "cases": sum(state.values()),
            "called": n_called, "allele_n": called, "carriers": carriers, "homo": homo,
            "alt_alleles": dict(alt_alleles), "other": dict(other), "state": dict(state),
            "filtered_alt": filtered_alt,
            "af": (sum(alt_alleles.values()) / called) if called else None,
            "carrier_pct": (carriers / n_called) if n_called else None})
    genes = defaultdict(lambda: {"cases": 0, "called": 0, "no_result": 0, "multi": 0,
                                 "haplo": Counter(), "diplo": Counter(), "pheno": Counter(), "filter": Counter()})
    databases = Counter()
    versions = Counter()
    for o in obs:
        t = o.get("targeted")
        if not t:
            continue
        databases[t.get("database") or "（未記錄）"] += 1
        versions[str(t.get("dragen") or "（未記錄）")] += 1
        for gene, c in t["genes"].items():
            g = genes[gene]
            g["cases"] += 1
            if c["filter"]:
                g["filter"][c["filter"]] += 1
            if c["phenotype"]:
                g["pheno"][c["phenotype"]] += 1
            if no_result(c["genotype"]):
                g["no_result"] += 1
                continue
            if ";" in c["genotype"]:
                g["multi"] += 1
                continue
            g["called"] += 1
            g["diplo"][c["genotype"]] += 1
            for h in split_diplotype(c["genotype"]):
                g["haplo"][h] += 1
    return {"sites": site_rows, "genes": genes, "databases": databases, "versions": versions}


# --------------------------------------------------------------- report ----
def pct(x: float | None, digits: int = 1) -> str:
    return "—" if x is None else f"{100 * x:.{digits}f}%"


def af_text(x: float | None) -> str:
    if x is None:
        return "—"
    return f"{x:.4f}" if x >= 0.001 or x == 0 else f"{x:.2e}"


def _alleles_text(site: dict, limit: int = 6) -> str:
    parts = []
    for alt, names in site["alleles"].items():
        label = "任一" if alt == "?" else alt
        shown = ", ".join(names[:limit]) + (f" 等 {len(names)} 個" if len(names) > limit else "")
        parts.append(f"{label}: {shown}" if len(site["alleles"]) > 1 or alt == "?" else shown)
    return "; ".join(parts) or "—"


def _md_escape(text: str) -> str:
    return text.replace("|", "\\|")


def gene_list(agg: dict) -> list[str]:
    present = {r["gene"] for r in agg["sites"]} | set(agg["genes"])
    return [g for g in GENE_ORDER if g in present] + sorted(present - set(GENE_ORDER))


def write_report(agg: dict, out: Path, meta: dict, *, all_sites: bool, top: int) -> None:
    lines = []
    p = lines.append
    p("# DRAGEN PGx 點位與 star allele 頻率")
    p("")
    p(f"- 產生時間：{meta['time']}")
    p(f"- 個案：{meta['cases']} 例（{meta['source']}）；gVCF 可讀 {meta['with_sites']} 例、targeted.json 可讀 {meta['with_targeted']} 例")
    p(f"- 位點定義：{meta['definition']}（{meta['n_sites']} 個位置、{meta['n_genes']} 個基因）")
    p("- DRAGEN star allele 資料庫：" + "、".join(f"{k}（{v}）" for k, v in agg["databases"].most_common()))
    p("")
    p("## 計算方式")
    p("")
    p("- **點位**：在每例 DRAGEN hard-filtered gVCF 取 PharmCAT 用來判讀的位置。該位置有變異紀錄就用它的基因型；"
      "被參考序列區塊涵蓋算 REF/REF；沒有任何紀錄算「沒有資料」；被前面開始的其他變異（例如缺失）涵蓋算「被其他變異涵蓋」。")
    p("- 只有 FILTER 為 PASS 的呼叫列入頻率；未通過過濾（例如 LowGQ）另外計數，表中「未通過過濾（帶 ALT）」括號內是其中帶 ALT 的人數；「沒有資料」含 gVCF 沒有紀錄、無法呼叫（./.）與被其他變異涵蓋。")
    p("- **AF**＝ALT 等位基因數 ÷ 可判讀的等位基因數（男性 chrX 只算一個）；**帶有**＝至少一個 ALT 的人數 ÷ 可判讀人數；"
      "**同型**＝兩個等位基因都是 ALT（男性 chrX 為半合子）。")
    p("- ALT 與 PharmCAT 定義不同（其他鹼基或不同長度的插入／缺失）列在「其他 ALT」，不計入 AF。")
    p("- **star allele／diplotype**：DRAGEN targeted.json 的判讀結果（CYP2D6、CYP2B6 取最上層物件）；"
      "有多個可能結果（以 ; 分隔）的另計，不計入頻率。")
    p("- 表中「相關 allele」是 PharmCAT 定義中帶有該 ALT 的 named allele；「任一」表示定義用了模糊碼。")
    p("")
    p("## 各基因摘要")
    p("")
    p("| 基因 | 定義位置 | 有人帶 ALT 的位置 | DRAGEN 有結果 | 最常見的非參考 allele（頻率） |")
    p("|---|---:|---:|---:|---|")
    by_gene = defaultdict(list)
    for r in agg["sites"]:
        by_gene[r["gene"]].append(r)
    for gene in gene_list(agg):
        rows = by_gene.get(gene, [])
        g = agg["genes"].get(gene)
        common = "—"
        if g and g["haplo"]:
            total = sum(g["haplo"].values())
            nonref = [(h, n) for h, n in g["haplo"].most_common() if h not in REFERENCE_NAMES.get(gene, {"*1"})]
            if nonref:
                common = ", ".join(f"{_md_escape(h)}（{pct(n / total)}）" for h, n in nonref[:3])
        called = f"{g['called']}/{g['cases']}" if g else "—"
        seen = sum(1 for r in rows if r["carriers"])
        p(f"| {gene} | {len(rows) or '—'} | {seen if rows else '—'} | {called} | {common} |")
    p("")
    for gene in gene_list(agg):
        p(f"## {gene}")
        p("")
        g = agg["genes"].get(gene)
        if g and g["cases"]:
            p(f"DRAGEN 判讀：{g['cases']} 例，有結果 {g['called']}、多個可能結果 {g['multi']}、沒有結果 {g['no_result']}"
              + ("；genotypeFilter：" + "、".join(f"{k} {v}" for k, v in g["filter"].most_common()) if g["filter"] else "") + "。")
            p("")
            total = sum(g["haplo"].values())
            if total:
                p("**Star allele（等位基因）頻率**")
                p("")
                p("| Allele | 數目 | 頻率 |")
                p("|---|---:|---:|")
                for h, n in g["haplo"].most_common():
                    p(f"| {_md_escape(h)} | {n} | {pct(n / total, 2)} |")
                p("")
                p("**Diplotype**" + (f"（前 {top} 名）" if len(g["diplo"]) > top else ""))
                p("")
                p("| Diplotype | 人數 | 比例 |")
                p("|---|---:|---:|")
                for d, n in g["diplo"].most_common(top):
                    p(f"| {_md_escape(d)} | {n} | {pct(n / g['called'], 2)} |")
                rest = sum(g["diplo"].values()) - sum(n for _, n in g["diplo"].most_common(top))
                if rest:
                    p(f"| 其他 {len(g['diplo']) - top} 種 | {rest} | {pct(rest / g['called'], 2)} |")
                p("")
            if g["pheno"]:
                p("**DRAGEN 表型**")
                p("")
                p("| 表型 | 人數 | 比例 |")
                p("|---|---:|---:|")
                pt = sum(g["pheno"].values())
                for k, n in g["pheno"].most_common():
                    p(f"| {_md_escape(k)} | {n} | {pct(n / pt, 2)} |")
                p("")
        rows = by_gene.get(gene, [])
        if rows:
            shown = rows if all_sites else [r for r in rows if r["carriers"] or r["other"] or r["filtered_alt"]]
            zero = len(rows) - len([r for r in rows if r["carriers"]])
            p(f"**PharmCAT 位點**：{len(rows)} 個位置，{len(rows) - zero} 個有人帶 ALT"
              + ("" if all_sites else f"；下表只列有人帶 ALT、其他 ALT 或未通過過濾帶 ALT 的 {len(shown)} 個位置") + "。")
            p("")
            if shown:
                p("| 位置 | rsID | 變異 | 相關 allele | 可判讀 | 帶有（人） | 同型（人） | AF | 其他 ALT | 未通過過濾（帶 ALT） | 沒有資料 |")
                p("|---|---|---|---|---:|---:|---:|---:|---|---:|---:|")
                for r in sorted(shown, key=lambda x: x["pos"]):
                    variant = f"{r['ref']}>{','.join(r['alts'])}"
                    other = ", ".join(f"{_md_escape(k)} ×{v}" for k, v in sorted(r["other"].items(), key=lambda kv: -kv[1])) or "—"
                    st = r["state"]
                    flt = st.get("filtered", 0)
                    nodata = st.get("nodata", 0) + st.get("nocall", 0) + st.get("overlap", 0)
                    p(f"| {r['chrom']}:{r['pos']} | {r['rsid'] or '—'} | {_md_escape(variant)} | {_md_escape(_alleles_text(r))} | "
                      f"{r['called']} | {r['carriers']}（{pct(r['carrier_pct'], 2)}） | {r['homo']} | {af_text(r['af'])} | "
                      f"{other} | {flt}（{r['filtered_alt']}） | {nodata} |")
                p("")
        elif not g:
            p("沒有資料。")
            p("")
    (out / "dragen_pgx_frequency.md").write_text("\n".join(lines) + "\n")


REFERENCE_NAMES = {"G6PD": {"B (reference)", "B"}, "CFTR": {"Reference", "ivacaftor non-responsive CFTR sequence"},
                   "RYR1": {"Reference"}, "CACNA1S": {"Reference"}, "NUDT15": {"*1"},
                   "ABCG2": {"rs2231142 reference (G)", "Reference"}, "VKORC1": {"rs9923231 reference (C)", "Reference"}}


def write_tsvs(agg: dict, out: Path) -> None:
    with open(out / "site_frequency.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["gene", "chrom", "pos", "rsid", "hgvs", "ref", "alts", "pharmcat_alleles", "cases", "called",
                    "alleles_called", "carriers", "carrier_pct", "homozygous", "alt_alleles", "af", "other_alt",
                    "filtered", "filtered_with_alt", "nocall", "overlap", "nodata"])
        for r in agg["sites"]:
            st = r["state"]
            w.writerow([r["gene"], r["chrom"], r["pos"], r["rsid"], r["hgvs"], r["ref"], ",".join(r["alts"]),
                        json.dumps(r["alleles"], ensure_ascii=False), r["cases"], r["called"], r["allele_n"],
                        r["carriers"], "" if r["carrier_pct"] is None else f"{r['carrier_pct']:.6f}", r["homo"],
                        json.dumps(r["alt_alleles"]), "" if r["af"] is None else f"{r['af']:.6f}",
                        json.dumps(r["other"]), st.get("filtered", 0), r["filtered_alt"], st.get("nocall", 0),
                        st.get("overlap", 0), st.get("nodata", 0)])
    for name, key in (("star_alleles.tsv", "haplo"), ("diplotypes.tsv", "diplo"), ("phenotypes.tsv", "pheno")):
        with open(out / name, "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["gene", "value", "n", "fraction"])
            for gene in gene_list(agg):
                g = agg["genes"].get(gene)
                if not g:
                    continue
                total = sum(g[key].values())
                for v, n in g[key].most_common():
                    w.writerow([gene, v, n, f"{n / total:.6f}"])


# ------------------------------------------------------------------ main ----
def read_recall(path: str, prefixes: list[str] | None) -> list[dict]:
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    seen, out = set(), []
    for r in rows:
        sid = r.get("sample") or ""
        if not sid or sid in seen:
            continue
        if prefixes and not any(sid.startswith(p) for p in prefixes):
            continue
        seen.add(sid)
        out.append(r)
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--recall", default=os.path.expanduser("~/pgx_recall_26T.tsv"),
                    help="inventory_dragen_pgx.py 的 recall.tsv（sample、gvcf、targeted 欄）")
    ap.add_argument("--sites", default=str(SITES))
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument("--prefix", action="append", help="只取這些 ID 開頭")
    ap.add_argument("--limit", type=int, default=0, help="只跑前 N 例（試跑）")
    ap.add_argument("--report-only", action="store_true", help="只用已存的 obs 重出報告")
    ap.add_argument("--refresh", action="store_true", help="不沿用已存的 obs")
    ap.add_argument("--all-sites", action="store_true", help="報告列出全部位置（預設只列有人帶 ALT 的）")
    ap.add_argument("--top", type=int, default=15, help="每個基因列出的 diplotype 數")
    args = ap.parse_args(argv)

    data, sites = load_sites(Path(args.sites))
    out = Path(args.out)
    cache = out / "obs"
    cache.mkdir(parents=True, exist_ok=True)
    rows = read_recall(args.recall, args.prefix)
    if args.limit:
        rows = rows[: args.limit]
    log(f"{len(rows)} 例，{len(sites)} 個 PharmCAT 位置；輸出 {out}")

    obs = []
    if args.report_only:
        for r in rows:
            path = cache / f"{r['sample']}.json"
            if path.is_file():
                obs.append(json.loads(path.read_text()))
    else:
        bcftools = tool("bcftools", "bcftools*.sif")
        if not bcftools:
            log("找不到 bcftools（PATH 或容器目錄）；只統計 targeted.json")
        regions = out / "regions.tsv"
        write_regions(sites, regions)
        t0 = time.time()
        with ThreadPoolExecutor(max_workers=max(1, args.jobs)) as pool:
            futs = {pool.submit(case_obs, r, sites, regions, bcftools, cache, args.refresh): r for r in rows}
            for i, fut in enumerate(as_completed(futs), 1):
                try:
                    obs.append(fut.result())
                except Exception as exc:  # pragma: no cover - server only
                    obs.append({"sample": futs[fut]["sample"], "sites": {}, "targeted": None, "errors": [str(exc)]})
                if i % 100 == 0 or i == len(rows):
                    log(f"{i}/{len(rows)}（{time.time() - t0:.0f} 秒）")
    with open(out / "errors.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["sample", "error"])
        for o in obs:
            for e in o.get("errors") or []:
                w.writerow([o["sample"], e])
    agg = aggregate(obs, sites)
    meta = {"time": time.strftime("%Y-%m-%d %H:%M"), "cases": len(obs),
            "source": Path(args.recall).name,
            "with_sites": sum(1 for o in obs if o.get("sites")),
            "with_targeted": sum(1 for o in obs if o.get("targeted")),
            "definition": f"{data.get('source')}，定義版本 {data.get('definition_version')}",
            "n_sites": len(sites), "n_genes": len(data["genes"])}
    write_report(agg, out, meta, all_sites=args.all_sites, top=args.top)
    write_tsvs(agg, out)
    n_err = sum(1 for o in obs if o.get("errors"))
    print(f"完成：{meta['cases']} 例（gVCF {meta['with_sites']}、targeted.json {meta['with_targeted']}；有錯誤 {n_err} 例）")
    print(f"報告：{out / 'dragen_pgx_frequency.md'}")
    print(f"表格：site_frequency.tsv、star_alleles.tsv、diplotypes.tsv、phenotypes.tsv；錯誤：errors.tsv")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
