#!/usr/bin/env python3
"""Read-only list of 院內常見 variants: which ones the ranking penalty hits
under the old rule and the gnomAD East Asian rule (× 2 and × 3).

    "$NGS_UI_VENV_PYTHON" scripts/inhouse_common_review.py
    "$NGS_UI_VENV_PYTHON" scripts/inhouse_common_review.py --ratio 1.5 --ratio 2 --ratio 3

Output (no sample IDs): NGS_UI_HOME/acmg_validation/inhouse_common_<time>/
report.md, summary.json, variants.tsv.  Nothing else is written.
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "backend"))


def main(argv=None) -> int:
    from app import config
    from app.services import inhouse_common_review, sample_layout

    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--out", type=Path, default=None)
    ap.add_argument("--ratio", type=float, action="append", default=None,
                    help="gnomAD EAS ratios to compare (default 2 and 3)")
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args(argv)
    out = args.out or Path(config.NGS_UI_HOME) / "acmg_validation" / f"inhouse_common_{time.strftime('%Y%m%d_%H%M%S')}"
    reviews = []
    for sid in sorted(set(sample_layout.iter_sample_ids())):
        path = sample_layout.review_tsv(sid)
        if path.is_file():
            reviews.append(path)
    summary = inhouse_common_review.run(
        out_dir=out, recurrence_db=Path(config.ACMG_WES_RECURRENCE_DB), inhouse_vcf=Path(config.INHOUSE_AF_DB),
        manual_db=Path(config.MANUAL_ACMG_DB), review_paths=reviews,
        ratios=tuple(sorted(set(args.ratio))) if args.ratio else inhouse_common_review.RATIOS,
        workers=args.workers)
    print(f"[inhouse-common-review] {summary['variants']} 個院內常見變異，{summary['in_review']} 個在 review TSV")
    print(f"[inhouse-common-review] 扣分（review TSV 內）：舊規則 {summary['old_penalised_in_review']}", end="")
    for key, value in summary.items():
        if key.startswith("penalised_x") and key.endswith("_in_review"):
            print(f"；{key[len('penalised_'):-len('_in_review')]} {value}", end="")
    print()
    print(f"[inhouse-common-review] 報告：{out}/report.md")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
