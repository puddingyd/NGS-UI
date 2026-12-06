#!/usr/bin/env python3
"""Build the ClinVar name table used when VEP gives no HGVSc (c.-N / c.*N).

Downloads ClinVar ``variant_summary.txt.gz`` beside the weekly ClinVar VCF
(skipped when unchanged) and writes ``clinvar_names.sqlite`` there
(env NGS_UI_CLINVAR_NAMES_DB), together with the MANE transcript structure
used to compute c.-N / c.*N for ClinVar variants named only genomically (MANE
Ensembl GTF from the ACMG references, <acmg_refs>/raw/).  The weekly ClinVar
update does the same, so running this by hand is only needed after deployment.

    python3 scripts/build_clinvar_names.py [--variant-summary FILE] [--mane-gtf FILE] [--force]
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


def refresh(variant_summary: Path | None = None, *, mane_gtf: Path | None = None, force: bool = False) -> dict:
    """Download (unless a file is given) and rebuild when a source changed."""
    mane_gtf = mane_gtf or clinvar_names.default_mane_gtf()
    if variant_summary is None:
        from download_references import fetch  # noqa: PLC0415
        variant_summary = clinvar_names.default_variant_summary()
        variant_summary.parent.mkdir(parents=True, exist_ok=True)
        fetch(clinvar_names.VARIANT_SUMMARY_URL, variant_summary, force=False)
    if not force and clinvar_names.is_current(variant_summary, mane_gtf=mane_gtf):
        return {"status": "current", "db": str(clinvar_names.db_path())}
    result = clinvar_names.build(variant_summary, mane_gtf=mane_gtf)
    return {"status": "built", **result, "mane_gtf": str(mane_gtf or "")}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--variant-summary", type=Path, default=None, help="local variant_summary.txt.gz (no download)")
    parser.add_argument("--mane-gtf", type=Path, default=None,
                        help="MANE Ensembl GTF [newest <acmg_refs>/raw/MANE.GRCh38.v*.ensembl_genomic.gtf.gz]")
    parser.add_argument("--force", action="store_true", help="rebuild even when current")
    args = parser.parse_args()
    print(json.dumps(refresh(args.variant_summary, mane_gtf=args.mane_gtf, force=args.force), ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
