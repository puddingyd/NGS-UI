#!/usr/bin/env python3
"""Check DRAGEN vs in-house CYP2D6 diplotypes against BAM evidence, all cases.

Research use (2026-12-13).  For every CYP2D6 row of the full-run per_gene.tsv
(batch_rerun_pgx.py) it reads the DRAGEN BAM once (3 samtools calls: baseline
depth, CYP2D6 depth, one mpileup) and asks the platform rule
(backend/app/services/cyp2d6_evidence.py) which diplotype the reads support.

Groups in the summary:
  identical      the two strings are the same (expect "兩邊相同，證據吻合")
  pheno_same     strings differ, CPIC phenotype the same
  pheno_diff     phenotypes differ, Indeterminate counted as different (the 45 checked by hand: 32 DRAGEN /
                 10 in-house / 3 undecided; the summary compares)
  indeterminate  both sides Indeterminate (n/a activity alleles)
  no_call        one side has no result (None, Unknown/Unknown)

Run on the server (repo directory; does not need a git pull):

    git fetch -q origin claude/plan-ngs-ui-RQW8J && rm -rf /tmp/cyp2d6v && mkdir -p /tmp/cyp2d6v && \\
    git archive FETCH_HEAD scripts/pgx_compare backend/app/services/cyp2d6_evidence.py \\
      backend/app/services/cyp2d6_definitions.json | tar -x -C /tmp/cyp2d6v && \\
    python3 /tmp/cyp2d6v/scripts/pgx_compare/cyp2d6_verify_batch.py --jobs 16

Raw observations are kept in --out/obs/{ID}.json, so a second run (or
--rescore-only) re-applies the rule without reading BAMs again.
Output --out (default /datalake_Intermediate/n102968/pgx_batch_26T/cyp2d6_verify):
verdicts.tsv, summary.tsv, manual_45.tsv, summary.json, errors.tsv, site_noise.tsv/json.

Rule v3: before scoring, the per-position background is learned from the
"identical" group (both callers agree) of this run and written to
site_noise.json / site_noise.tsv; --noise FILE uses a saved table instead,
--no-noise turns it off (v2 behaviour).
"""
from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import os
import sys
import time
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import cyp2d6_evidence as ev  # noqa: E402  (scripts/pgx_compare/cyp2d6_evidence.py)

BATCH = ev.BATCH
MANUAL = {}
for _ids, _v in (("01054 01137 01160 01240 01468 01588 01596 00088 00285 00448 00590 "
                  "00633 00903 01302 01362 01449 01592 01615 01690 01760 00150 00488 "
                  "00591 00688 00757 01535 00841 01217 00765 00106 00689 00754", "DRAGEN"),
                 ("00950 01167 01195 01561 00575 01500 01356 00024 00703 01304", "in-house"),
                 ("01206 00062 01262", "未定")):
    for _x in _ids.split():
        MANUAL["26T" + _x] = _v


def load_rules(path: str | None):
    cand = [Path(path)] if path else [
        HERE.parent.parent / "backend/app/services/cyp2d6_evidence.py"]
    for p in cand:
        if p.exists():
            spec = importlib.util.spec_from_file_location("cyp2d6_rules", p)
            mod = importlib.util.module_from_spec(spec)
            sys.modules[spec.name] = mod
            spec.loader.exec_module(mod)
            return mod
    raise SystemExit(f"找不到判讀規則：{cand[0]}")


def read_rows(per_gene: str, column: str) -> list[dict]:
    rows = []
    with open(per_gene, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r.get("gene") == "CYP2D6":
                rows.append({"sample": r["sample"], "dragen": r.get("dragen", ""),
                             "inhouse": r.get(column, ""), "flag": r.get(f"{column}=D", "")})
    return rows


def read_recall(path: str) -> dict[str, str]:
    if not path or not os.path.exists(path):
        return {}
    with open(path, newline="") as fh:
        return {r["sample"]: r.get("bam", "") for r in csv.DictReader(fh, delimiter="\t")}


def group_of(rules, row: dict) -> str:
    d, h = (row["dragen"] or "").strip(), (row["inhouse"] or "").strip()
    try:
        rules.parse_options(d)
        rules.parse_options(h)
    except rules.ParseError:
        return "no_call"
    if row["flag"] == "=" or d == h:
        return "identical"
    pd, ph = rules.phenotype(rules.activity(d)), rules.phenotype(rules.activity(h))
    if pd == ph:
        return "indeterminate" if pd == "Indeterminate" else "pheno_same"
    return "pheno_diff"


def side_of(verdict: str) -> str:
    if verdict.startswith("dragen"):
        return "DRAGEN"
    if verdict.startswith("inhouse"):
        return "in-house"
    return "未定"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--per-gene", default=f"{BATCH}/report/per_gene.tsv")
    ap.add_argument("--column", default="m0_flt", help="in-house column of per_gene.tsv")
    ap.add_argument("--recall", default=os.path.expanduser("~/pgx_recall_26T.tsv"),
                    help="inventory recall.tsv (BAM paths); missing -> search raw roots")
    ap.add_argument("--rules", help="path of cyp2d6_evidence.py rule module")
    ap.add_argument("--params", help="JSON file overriding rule PARAMS (recalibration)")
    ap.add_argument("--out", default=f"{BATCH}/cyp2d6_verify")
    ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument("--sample", nargs="*", help="only these samples")
    ap.add_argument("--groups", help="comma list, e.g. pheno_diff,pheno_same")
    ap.add_argument("--limit", type=int)
    ap.add_argument("--rescore-only", action="store_true", help="use saved obs only")
    ap.add_argument("--noise", help="site_noise.json to use instead of learning it")
    ap.add_argument("--no-noise", action="store_true", help="do not use per-position background")
    args = ap.parse_args()

    rules = load_rules(args.rules)
    params = dict(rules.PARAMS)
    if args.params:
        params.update(json.load(open(args.params)))
    rows = read_rows(args.per_gene, args.column)
    if not rows:
        print(f"{args.per_gene} 沒有 CYP2D6 列", file=sys.stderr)
        return 1
    for r in rows:
        r["group"] = group_of(rules, r)
    if args.sample:
        rows = [r for r in rows if r["sample"] in set(args.sample)]
    if args.groups:
        rows = [r for r in rows if r["group"] in set(args.groups.split(","))]
    if args.limit:
        rows = rows[:args.limit]
    out = Path(args.out)
    (out / "obs").mkdir(parents=True, exist_ok=True)
    print(f"[cyp2d6] {len(rows)} 例；規則 {rules.VERSION}；輸出 {out}")

    samtools = ev.tool("samtools", "*samtools*.sif")
    if not samtools and not args.rescore_only:
        print("找不到 samtools（PATH 或容器目錄）", file=sys.stderr)
        return 1
    recall = read_recall(args.recall)
    errors = []

    def obs_for(r: dict):
        path = out / "obs" / f"{r['sample']}.json"
        if path.exists():
            try:
                o = json.loads(path.read_text())
                current = getattr(rules, "OBS_VERSION", rules.VERSION)
                accepted = getattr(rules, "OBS_VERSIONS", {current})
                if o.get("version") == current or (args.rescore_only and o.get("version") in accepted):
                    return o
            except ValueError:
                pass
        if args.rescore_only:
            return None
        bam = recall.get(r["sample"]) or ev.find_sample(r["sample"])["bam"]
        if not bam or not os.path.exists(bam):
            errors.append((r["sample"], f"找不到 BAM：{bam or '-'}"))
            return None
        o = rules.collect(bam, samtools, ev.run)
        if not o.get("base"):
            errors.append((r["sample"], f"baseline 深度為 0：{bam}"))
            return None
        tmp = path.with_suffix(".tmp")
        tmp.write_text(json.dumps(o))
        os.replace(tmp, path)
        return o

    t0 = time.time()
    obs = {}
    todo = [r for r in rows if r["group"] != "no_call"]
    with ThreadPoolExecutor(max_workers=max(1, args.jobs)) as pool:
        futs = {pool.submit(obs_for, r): r for r in todo}
        for i, f in enumerate(as_completed(futs), 1):
            r = futs[f]
            try:
                obs[r["sample"]] = f.result()
            except Exception as exc:  # pragma: no cover - server only
                errors.append((r["sample"], f"{type(exc).__name__}: {exc}"))
            if i % 100 == 0 or i == len(todo):
                print(f"[cyp2d6] 證據 {i}/{len(todo)}（{time.time() - t0:.0f} 秒）", flush=True)

    noise_info = None
    if args.no_noise or not hasattr(rules, "learn_site_noise"):
        params["site_noise"] = {}
    elif args.noise:
        params["site_noise"] = json.load(open(args.noise)).get("site_noise", {})
    else:
        noise_info = rules.learn_site_noise(
            ((r["dragen"], obs.get(r["sample"]) or {}) for r in rows if r["group"] == "identical"), params)
        params["site_noise"] = noise_info["site_noise"]
        (out / "site_noise.json").write_text(json.dumps(
            {"rules": rules.VERSION, **noise_info}, ensure_ascii=False, indent=1))
        with open(out / "site_noise.tsv", "w") as fh:
            fh.write("site\tlabel\tcases\tq95\televated_cases\tnoise_sd\n")
            for key, d in noise_info["sites"].items():
                tau = noise_info["site_noise"].get(key)
                if tau is None and d["elevated"] == 0:
                    continue
                fh.write(f"{key}\t{rules.site_label(key)}\t{d['n']}\t{d['q']}\t{d['elevated']}\t"
                         f"{'' if tau is None else tau}\n")
        print(f"[cyp2d6] 背景：由 {noise_info['cases']} 例兩邊相同的個案估計，"
              f"{len(noise_info['site_noise'])} 個位置加上背景")

    fields = ["sample", "group", "manual", "verdict", "verdict_zh", "delta", "dragen", "inhouse",
              "dragen_phenotype", "inhouse_phenotype", "dragen_score", "inhouse_score",
              "dragen_fits", "inhouse_fits", "cn_ex1", "cn_body", "cn_ex9", "reasons", "error"]
    table = []
    for r in rows:
        o = obs.get(r["sample"]) or {}
        res = rules.compare(r["dragen"], r["inhouse"], o, params)
        row = {"sample": r["sample"], "group": r["group"], "manual": MANUAL.get(r["sample"], "")}
        row.update(rules.summarize(res))
        for w in ("ex1", "body", "ex9"):
            v = (o.get("cn") or {}).get(w)
            row[f"cn_{w}"] = "" if v is None else f"{v:.2f}"
        table.append(row)
    with open(out / "verdicts.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(table)

    order = ["identical", "pheno_same", "indeterminate", "pheno_diff", "no_call"]
    verdicts = list(rules.VERDICT_ZH)
    count = defaultdict(Counter)
    for row in table:
        count[row["group"]][row["verdict"]] += 1
    with open(out / "summary.tsv", "w") as fh:
        fh.write("group\tn\t" + "\t".join(verdicts) + "\n")
        for g in order:
            if count[g]:
                fh.write(f"{g}\t{sum(count[g].values())}\t" +
                         "\t".join(str(count[g][v]) for v in verdicts) + "\n")
    manual = Counter()
    with open(out / "manual_45.tsv", "w") as fh:
        fh.write("sample\tmanual\trule\tverdict\tdelta\tdragen\tinhouse\treasons\n")
        for row in table:
            if row["manual"]:
                s = side_of(row["verdict"])
                manual[(row["manual"], s)] += 1
                fh.write(f"{row['sample']}\t{row['manual']}\t{s}\t{row['verdict_zh']}\t{row['delta']}\t"
                         f"{row['dragen']}\t{row['inhouse']}\t{row['reasons']}\n")
    with open(out / "errors.tsv", "w") as fh:
        fh.write("sample\terror\n")
        for sid, msg in errors:
            fh.write(f"{sid}\t{msg}\n")
    summary = {"rules": rules.VERSION, "params": params,
               "noise_sites": len(params.get("site_noise") or {}), "column": args.column,
               "per_gene": args.per_gene, "n": len(table), "errors": len(errors),
               "groups": {g: dict(count[g]) for g in order if count[g]},
               "manual_vs_rule": {f"{a}->{b}": n for (a, b), n in sorted(manual.items())}}
    (out / "summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=1))

    zh = rules.VERDICT_ZH
    print("\n各組判讀結果（例數）：")
    for g in order:
        if count[g]:
            parts = "、".join(f"{zh[v]} {n}" for v, n in count[g].most_common())
            print(f"  {g}（{sum(count[g].values())}）：{parts}")
    if manual:
        print("\n人工判讀 45 筆 → 規則：")
        for (a, b), n in sorted(manual.items()):
            print(f"  人工 {a} → 規則 {b}：{n}")
    if errors:
        print(f"\n{len(errors)} 例無法取得證據，見 errors.tsv")
    print(f"\n完成，{time.time() - t0:.0f} 秒；結果在 {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
