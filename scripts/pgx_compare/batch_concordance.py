#!/usr/bin/env python3
"""Batch, read-only: published in-house PGx (07_pgx) vs DRAGEN targeted.json.

Uses the platform's own comparison rules (backend/app/services/pgx_concordance,
RULE_VERSION 2), the same ones the UI badges use. Nothing is written into the
sample folders; output goes to --out only.

Run from the NGS-UI repo on the server (stdlib only, any python3 >= 3.8):

    cd /datalake_Intermediate/pipeline/NGS_UI/NGS-UI
    git fetch -q origin claude/plan-ngs-ui-RQW8J
    git show FETCH_HEAD:scripts/pgx_compare/batch_concordance.py > /tmp/pgx_batch.py
    python3 /tmp/pgx_batch.py --backend backend

The backend package is imported from --backend (default: ./backend), so the
rules are the deployed ones. Per-sample files contain sample IDs; the terminal
summary contains only counts and genotype patterns.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import re
import sys
import time
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

STATUSES = ("same", "phase_compatible", "different", "uncomparable", "unavailable")
# DRAGEN missingVariantSites ids carry the genotype fields; a FILTER token is a
# word such as LowGQ / LowDepth / DRAGENSnpHardQUAL. PASS or "." is not a filter.
_POS = re.compile(r"(?:chr)?(?:[0-9]{1,2}|X|Y|M|MT)[:_-]([0-9]{3,})", re.I)
_FILTER = re.compile(r"(?<![A-Za-z0-9])(Low[A-Za-z0-9]*|DRAGEN[A-Za-z0-9]*|[A-Za-z]*Hard[A-Za-z0-9]*|"
                     r"base_quality|mapping_quality|weak_evidence|strand_artifact|"
                     r"fragment_length|panel_of_normals|plasmid|lod_fstar|"
                     r"[A-Za-z]*[Mm]osaic[A-Za-z0-9]*|non_homref_normal|alt_allele_in_normal)"
                     r"(?![A-Za-z0-9])")


def log(msg):
    print(msg, file=sys.stderr, flush=True)


def site_info(site):
    """(position or None, filters, raw id) for one missingVariantSites entry."""
    raw = json.dumps(site, ensure_ascii=False) if isinstance(site, dict) else str(site)
    ident = str(site.get("id") if isinstance(site, dict) else site)
    m = _POS.search(ident) or _POS.search(raw)
    pos = int(m.group(1)) if m else None
    filters = sorted({f for f in _FILTER.findall(raw) if f.upper() != "PASS"})
    return pos, filters, ident


def nonref_calls(details):
    out = []
    for v in details.get("comparison_variants") or details.get("variants") or []:
        call, ref = str(v.get("call") or ""), str(v.get("reference") or "")
        alleles = [a for a in re.split(r"[/|]", call) if a]
        if not alleles or not ref or all(a == ref for a in alleles):
            continue
        out.append((v.get("pos"), f"{v.get('chr')}:{v.get('pos')} {call}"))
    return out


def select_samples(sample_layout, only, suffix):
    """DRAGEN cases with a PharmCAT report; one UI ID per source sample."""
    skipped = Counter()
    chosen = {}
    ids = sorted(only) if only else sorted(sample_layout.iter_sample_ids())
    for sid in ids:
        source = sample_layout._pipeline_source(sid)
        ptype = str(source.get("pipeline_type") or "")
        if not only:
            if ptype and ptype != "dragen":
                skipped["not_dragen"] += 1
                continue
            if not ptype and not sid.endswith(suffix):
                skipped["not_dragen"] += 1
                continue
        src = sample_layout.source_sample_id(sid)
        prev = chosen.get(src)
        # Prefer the explicit -dragen folder when two UI IDs share a source.
        if prev is None or (sid.endswith(suffix) and not prev.endswith(suffix)):
            if prev is not None:
                skipped["duplicate_source"] += 1
            chosen[src] = sid
        else:
            skipped["duplicate_source"] += 1
    return sorted(chosen.values()), skipped


def compare_sample(sid, mods):
    pc, sample_layout, load_pgx = mods
    result = {"sample": sid, "source": sample_layout.source_sample_id(sid), "rows": [], "error": ""}
    pharmcat = sample_layout.pharmcat_json(sid)
    tsv = sample_layout.pgx_tsv(sid)
    if not pharmcat.is_file():
        result["error"] = "no_pharmcat_report"
        return result
    try:
        pgx = load_pgx(tsv, pharmcat)
        data, _digest = pc._targeted(sid)
    except Exception as exc:  # one bad case must not stop the batch
        result["error"] = f"read_error: {exc}"
        return result
    if not data:
        result["error"] = "no_dragen_targeted"
        return result
    identity = pgx.get("source_identity") or {}
    if identity.get("sample_id") and identity["sample_id"] != result["source"]:
        result["error"] = "pharmcat_sample_mismatch"
        return result
    result["pharmcat_version"] = pgx.get("pharmcat_version", "")
    result["data_version"] = pgx.get("data_version", "")
    result["dragen_db"] = ""
    mapping = {x["gene"]: x for x in data.get("locusAnnotations", []) if isinstance(x, dict) and x.get("gene")}
    for key in ("cyp2d6", "cyp2b6"):
        if isinstance(data.get(key), dict):
            mapping[key.upper()] = data[key]
    for gene in pc.GENES:
        payload = (pgx.get("genes") or {}).get(gene) or {}
        dr = mapping.get(gene) or {}
        if dr.get("starAlleleDatabaseSource") and not result["dragen_db"]:
            result["dragen_db"] = dr["starAlleleDatabaseSource"]
        row = pc.compare_gene(gene, payload, dr)
        details = payload.get("details") or {}
        sites = [site_info(s) for s in dr.get("missingVariantSites") or []]
        filtered = [s for s in sites if s[1]]
        filtered_pos = {s[0] for s in filtered if s[0] is not None}
        calls = nonref_calls(details)
        explained = [text for pos, text in calls if pos in filtered_pos]
        result["rows"].append({
            "gene": gene,
            "status": row["status"],
            "platform": " ; ".join(row["platform_genotypes"]),
            "dragen": row["dragen_genotype"],
            "dragen_gq": "" if row.get("genotype_quality") is None else str(row["genotype_quality"]),
            "dragen_filter": row.get("genotype_filter") or "",
            "dragen_filtered_sites": len(filtered),
            "filter_names": ",".join(sorted({f for s in filtered for f in s[1]})),
            "inhouse_nonref_at_dragen_filtered": " | ".join(explained),
            "dragen_filtered_ids": " | ".join(s[2] for s in filtered[:10]),
            "badges": ",".join(row["badges"]),
        })
    return result


def pattern(row):
    return f"{row['platform'] or '—'}  vs DRAGEN {row['dragen'] or '—'}"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--backend", default="backend", help="NGS-UI backend 目錄（預設 ./backend）")
    ap.add_argument("--out", default="", help="輸出目錄（預設 /tmp/pgx_batch_<時間>）")
    ap.add_argument("--sample", action="append", default=[], help="只跑指定個案（可重複；不檢查是否 DRAGEN）")
    ap.add_argument("--suffix", default="-dragen", help="沒有 pipeline_source.json 時以此後綴判斷 DRAGEN 個案")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--top", type=int, default=8, help="每個基因列出前 N 種不一致組合")
    args = ap.parse_args(argv)

    backend = Path(args.backend).resolve()
    if not (backend / "app" / "services" / "pgx_concordance.py").is_file():
        ap.error(f"找不到 {backend}/app/services/pgx_concordance.py，請在 NGS-UI repo 目錄執行或指定 --backend")
    sys.path.insert(0, str(backend))
    from app.services import pgx_concordance as pc, sample_layout  # noqa: E402
    from app.adapters.pgx_tsv import load_pgx  # noqa: E402

    out = Path(args.out or f"/tmp/pgx_batch_{time.strftime('%Y%m%d_%H%M%S')}")
    out.mkdir(parents=True, exist_ok=True)
    log(f"tertiary root: {sample_layout.unified_root()}；比對規則 RULE_VERSION {pc.RULE_VERSION}")
    samples, skipped = select_samples(sample_layout, args.sample, args.suffix)
    log(f"候選 DRAGEN 個案 {len(samples)} 例（略過：{dict(skipped) or '無'}）")

    mods = (pc, sample_layout, load_pgx)
    results = []
    started = time.time()
    with ThreadPoolExecutor(max_workers=max(1, args.workers)) as pool:
        for i, res in enumerate(pool.map(lambda s: compare_sample(s, mods), samples), 1):
            results.append(res)
            if i % 100 == 0 or i == len(samples):
                log(f"  {i}/{len(samples)}（{time.time() - started:.0f} 秒）")

    fields = ["sample", "source", "gene", "status", "platform", "dragen", "dragen_gq", "dragen_filter",
              "dragen_filtered_sites", "filter_names", "inhouse_nonref_at_dragen_filtered",
              "dragen_filtered_ids", "badges"]
    errors = Counter()
    by_gene = defaultdict(Counter)
    patterns = defaultdict(Counter)
    explained = Counter()
    discordant_samples = defaultdict(list)
    versions = Counter()
    compared = 0
    with (out / "per_gene.tsv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for res in results:
            if res["error"]:
                errors[res["error"].split(":")[0]] += 1
                continue
            compared += 1
            versions[(res.get("pharmcat_version", ""), res.get("data_version", ""), res.get("dragen_db", ""))] += 1
            for row in res["rows"]:
                w.writerow({"sample": res["sample"], "source": res["source"], **row})
                by_gene[row["gene"]][row["status"]] += 1
                if row["status"] == "different":
                    patterns[row["gene"]][pattern(row)] += 1
                    discordant_samples[res["sample"]].append(row["gene"])
                    if row["inhouse_nonref_at_dragen_filtered"]:
                        explained[row["gene"]] += 1
    with (out / "errors.tsv").open("w", encoding="utf-8") as fh:
        fh.write("sample\terror\n")
        for res in results:
            if res["error"]:
                fh.write(f"{res['sample']}\t{res['error']}\n")
    with (out / "discordant_samples.tsv").open("w", encoding="utf-8") as fh:
        fh.write("sample\tgenes\n")
        for sid, genes in sorted(discordant_samples.items()):
            fh.write(f"{sid}\t{','.join(genes)}\n")

    summary = {"compared": compared, "errors": dict(errors), "skipped": dict(skipped),
               "rule_version": pc.RULE_VERSION, "by_gene": {g: dict(c) for g, c in by_gene.items()},
               "explained_by_dragen_filtered_site": dict(explained),
               "patterns": {g: c.most_common() for g, c in patterns.items()},
               "versions": [[list(k), n] for k, n in versions.most_common()]}
    (out / "summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=1), encoding="utf-8")

    print(f"===== 比對 {compared} 例（無法比對的個案：{dict(errors) or '無'}）=====")
    print("版本（PharmCAT / PharmCAT data / DRAGEN 資料庫）：")
    for (pv, dv, db), n in versions.most_common(6):
        print(f"  {n:5d}  {pv or '—'} / {dv or '—'} / {db or '—'}")
    print()
    head = f"{'gene':9s}" + "".join(f"{s:>17s}" for s in STATUSES) + f"{'一致率':>10s}{'不一致中 DRAGEN 有過濾點':>26s}"
    print(head)
    for gene in pc.GENES:
        c = by_gene.get(gene, Counter())
        agree = c["same"] + c["phase_compatible"]
        denom = agree + c["different"]
        rate = f"{100 * agree / denom:.1f}%" if denom else "—"
        print(f"{gene:9s}" + "".join(f"{c[s]:>17d}" for s in STATUSES) + f"{rate:>10s}"
              + f"{explained[gene]:>14d}/{c['different']:<5d}")
    print()
    print("（一致率 = (same + phase_compatible) / (same + phase_compatible + different)；"
          "uncomparable 是寫法無法比對，unavailable 是任一邊沒有結果）")
    print("（「DRAGEN 有過濾點」= in-house 在該基因有非 ref 呼叫，且同一位置 DRAGEN 的 missingVariantSites 有 FILTER）")
    for gene in pc.GENES:
        if not patterns.get(gene):
            continue
        print(f"\n===== {gene} 不一致組合（前 {args.top} 種，共 {by_gene[gene]['different']} 例）=====")
        for text, n in patterns[gene].most_common(args.top):
            print(f"  {n:5d}  {text}")
    print(f"\n有不一致基因的個案 {len(discordant_samples)} 例")
    print(f"輸出在 {out}：per_gene.tsv、discordant_samples.tsv、errors.tsv、summary.json")
    return 0


if __name__ == "__main__":
    sys.exit(main())
