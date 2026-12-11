#!/usr/bin/env python3
"""Show a gene's known-pathogenic-variant frequencies and the BS1 / PM2 limits they give.

    "$NGS_UI_VENV_PYTHON" scripts/acmg_engine/show_gene_af.py G6PD
    "$NGS_UI_VENV_PYTHON" scripts/acmg_engine/show_gene_af.py G6PD GJB2 --top 15 --variant chrX-154532969-G-A

Read-only.  Reads gene_af.sqlite (build_gene_af.py) and OMIM inheritance;
limits are shown for the rulebook's ``frequency.gene_threshold`` settings with
the rule switched on, whatever its current ``enabled`` value.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "backend"))

from app.services.acmg_engine import runner  # noqa: E402
from app.services.acmg_engine.engine import Context, frequency_limits, load_rulebook  # noqa: E402
from app.services.acmg_engine.validation import merge_rulebook  # noqa: E402


def _af(value) -> str:
    return "—" if value is None else f"{float(value):.5g}"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("genes", nargs="+")
    ap.add_argument("--top", type=int, default=10)
    ap.add_argument("--variant", default="", help="variant key to leave out (as the engine does for itself)")
    ap.add_argument("--refs-dir", type=Path, default=None)
    ap.add_argument("--set", action="append", default=[], metavar="NAME=VALUE",
                    help="override a gene_threshold setting, e.g. --set min_stars=2 --set rank=1")
    args = ap.parse_args(argv)
    refs = runner.open_references(args.refs_dir)
    if "gene_af" not in refs.available:
        print("沒有 gene_af.sqlite，請先跑 scripts/acmg_engine/build_gene_af.py", file=sys.stderr)
        return 2
    overrides = {"enabled": True}
    for item in args.set:
        name, _, value = item.partition("=")
        overrides[name.strip()] = json.loads(value)
    book = merge_rulebook(load_rulebook(), {"frequency": {"gene_threshold": overrides}})
    base = load_rulebook()
    cfg = book["frequency"]["gene_threshold"]
    print(f"設定：≥{cfg['min_stars']}★、第 {cfg['rank']} 高、至少 {cfg['min_variants']} 個、"
          f"{'只放寬' if cfg.get('only_raise', True) else '可放寬也可收緊'}、PM2 比例 {cfg['pm2_ratio']}")
    for gene in args.genes:
        rows = refs.gene_plp_af(gene) or []
        moi = runner.omim_moi(gene)
        stars = [sum(1 for r in rows if r["stars"] >= s) for s in (1, 2)]
        print(f"\n== {gene}（OMIM {','.join(sorted(moi or ())) or '未知'}）："
              f"ClinVar P/LP ≥1★ {stars[0]} 個、≥2★ {stars[1]} 個；AF > 0 的 {sum(1 for r in rows if r['af'] > 0)} 個")
        print("  排名  AF（引擎尺度）  grpmax AF（族群）  星等  變異")
        for i, r in enumerate(rows[:args.top], 1):
            mark = "（本變異，排除）" if r["variant_key"] == args.variant else ""
            print(f"  {i:>3}  {_af(r['af']):>12}  {_af(r['af_grpmax']):>10} {r['grpmax'] or '':<4}  "
                  f"{r['stars']}★  {r['variant_key']} {r['name']}{mark}")
        ctx = Context(test_type="WES", moi=moi, refs=refs)
        old = frequency_limits(ctx, base, gene, args.variant)
        new = frequency_limits(ctx, book, gene, args.variant)
        glimit = new.get("gene_limit")
        if glimit:
            print(f"  參考頻率：第 {glimit['rank']} 高 {_af(glimit['value'])}（{glimit['name'] or glimit['variant']}，"
                  f"共 {glimit['n']} 個合格變異）")
        else:
            print("  參考頻率：無（合格變異不足或頻率為 0），沿用原本門檻")
        print(f"  BS1 門檻：原本 {_af(old['bs1'])}（{old['bs1_source']}）→ {_af(new['bs1'])}（{new['bs1_source']}）")
        print(f"  PM2 上限：原本 {_af(old['pm2'])}（{old['pm2_source']}）→ {_af(new['pm2'])}（{new['pm2_source']}）")
    return 0


if __name__ == "__main__":
    sys.exit(main())
