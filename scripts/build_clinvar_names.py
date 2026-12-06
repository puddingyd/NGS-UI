#!/usr/bin/env python3
"""Build the ClinVar name table used when VEP gives no HGVSc (c.-N / c.*N).

Downloads ClinVar ``variant_summary.txt.gz`` beside the weekly ClinVar VCF
(skipped when unchanged) and writes ``clinvar_names.sqlite`` there
(env NGS_UI_CLINVAR_NAMES_DB).  The weekly ClinVar update does the same, so
running this by hand is only needed once after deployment.

    python3 scripts/build_clinvar_names.py [--variant-summary FILE] [--force]
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "backend"))
sys.path.insert(0, str(REPO / "scripts" / "acmg_engine"))

from app.services import clinvar_names  # noqa: E402


def refresh(variant_summary: Path | None = None, *, force: bool = False) -> dict:
    """Download (unless a file is given) and rebuild when the source changed."""
    if variant_summary is None:
        from download_references import fetch  # noqa: PLC0415
        variant_summary = clinvar_names.default_variant_summary()
        variant_summary.parent.mkdir(parents=True, exist_ok=True)
        fetch(clinvar_names.VARIANT_SUMMARY_URL, variant_summary, force=False)
    if not force and clinvar_names.is_current(variant_summary):
        return {"status": "current", "db": str(clinvar_names.db_path())}
    return {"status": "built", **clinvar_names.build(variant_summary)}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--variant-summary", type=Path, default=None, help="local variant_summary.txt.gz (no download)")
    parser.add_argument("--force", action="store_true", help="rebuild even when current")
    args = parser.parse_args()
    print(json.dumps(refresh(args.variant_summary, force=args.force), ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
