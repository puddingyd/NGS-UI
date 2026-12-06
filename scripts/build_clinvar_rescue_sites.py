#!/usr/bin/env python3
"""Build the Research-only ClinVar rescue site list (in-house WES).

ClinVar P/LP (not conflicting, any review status) outside the original
capture BED but within 100 bp of it, plus the calling windows.  Written to
``<platform reference>/ngs_ui/clinvar_rescue/`` (env NGS_UI_CLINVAR_RESCUE_DIR).
The weekly ClinVar update rebuilds it and the tertiary worker rebuilds it when
ClinVar or the target BED changed, so running this by hand is only needed to
check the counts.

    python3 scripts/build_clinvar_rescue_sites.py [--force]
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "backend"))

from app.services import clinvar_rescue  # noqa: E402


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--clinvar", type=Path, default=None, help="ClinVar GRCh38 VCF (default: weekly clinvar_latest)")
    parser.add_argument("--bed", type=Path, default=None, help="capture target BED (default: Illumina Exome v1.2)")
    parser.add_argument("--out", type=Path, default=None, help="output directory")
    parser.add_argument("--force", action="store_true", help="rebuild even when current")
    args = parser.parse_args()
    clinvar = args.clinvar or clinvar_rescue.clinvar_vcf()
    bed = args.bed or clinvar_rescue.target_bed()
    out = args.out or clinvar_rescue.sites_dir()
    if args.force:
        manifest = clinvar_rescue.build_sites(clinvar=clinvar, bed=bed, out_dir=out)
    else:
        manifest = clinvar_rescue.ensure_sites(out, clinvar=clinvar, bed=bed)
    print(json.dumps({k: manifest.get(k) for k in ("clinvar_release", "target_bed", "pad", "counts", "built_at")},
                     ensure_ascii=False, indent=2))
    print(f"output: {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
