#!/usr/bin/env python3
"""Build ``gene_af.sqlite``: gnomAD AF of every ClinVar ≥1★ P/LP variant (gene-specific BS1 / PM2).

    "$NGS_UI_VENV_PYTHON" scripts/acmg_engine/build_gene_af.py
    "$NGS_UI_VENV_PYTHON" scripts/acmg_engine/build_gene_af.py --gene G6PD --gene GJB2 --out /tmp/gene_af_test

Inputs (defaults in brackets):
  --clinvar   ClinVar variant_summary   [<refs>/raw/variant_summary.txt.gz]
  --gnomad-dir  gnomAD v4.1 genome VCFs [/home/pipeline/reference/hg38/tertiary/gnomad]
  --dbnsfp    dbNSFP files (repeatable) [pipeline 4.9c and 5.3a]
Output: <--out>/gene_af.sqlite (atomic replace) [NGS_UI_ACMG_REFS_DIR].

Needs ``bcftools`` and ``tabix``.  Read-only on the sources; about 10–40
minutes for all genes.  The engine reads the table only when the rulebook's
``frequency.gene_threshold.enabled`` is true; building it changes the
reference version, so stored results show as stale until recomputed.
"""
from __future__ import annotations

import argparse
import json
import shutil
import sys
import time
from email.utils import parsedate_to_datetime
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "backend"))

from app import config  # noqa: E402
from app.services.acmg_engine import gene_af  # noqa: E402

PIPELINE_TERTIARY = Path("/home/pipeline/reference/hg38/tertiary")


def _release(path: Path) -> str:
    """Last-Modified date from download_references.py's sidecar, else the file date."""
    try:
        modified = json.loads(path.with_name(path.name + ".json").read_text(encoding="utf-8")).get("last_modified")
        if modified:
            return parsedate_to_datetime(modified).date().isoformat()
    except (OSError, ValueError, TypeError):
        pass
    return time.strftime("%Y-%m-%d", time.localtime(path.stat().st_mtime))


def main(argv=None) -> int:
    refs_dir = Path(config.ACMG_REFS_DIR)
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--clinvar", type=Path, default=refs_dir / "raw" / "variant_summary.txt.gz")
    ap.add_argument("--gnomad-dir", type=Path, default=PIPELINE_TERTIARY / "gnomad")
    ap.add_argument("--dbnsfp", type=Path, action="append", default=None,
                    help="dbNSFP file (repeatable; default: the pipeline's 4.9c and 5.3a)")
    ap.add_argument("--out", type=Path, default=refs_dir)
    ap.add_argument("--gene", action="append", default=[], help="only these genes (for a quick test)")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--clinvar-release", default="")
    args = ap.parse_args(argv)
    dbnsfp = args.dbnsfp or [PIPELINE_TERTIARY / "dbnsfp" / "dbNSFP4.9c_with_pknn_grch38.gz",
                             PIPELINE_TERTIARY / "dbnsfp" / "dbNSFP5.3a_with_pknn_grch38.gz"]
    for tool in ("bcftools", "tabix"):
        if not shutil.which(tool):
            raise SystemExit(f"找不到 {tool}")
    if not args.clinvar.is_file():
        raise SystemExit(f"找不到 ClinVar variant_summary：{args.clinvar}")
    if not gene_af.gnomad_genome_path(args.gnomad_dir, "1").is_file():
        raise SystemExit(f"找不到 gnomAD genome VCF：{gene_af.gnomad_genome_path(args.gnomad_dir, '1')}")
    missing = [str(p) for p in dbnsfp if not Path(p).is_file()]
    if missing:
        print(f"警告：找不到 dbNSFP {missing}，略過", file=sys.stderr)
    dbnsfp = [p for p in dbnsfp if Path(p).is_file()]
    release = args.clinvar_release or _release(args.clinvar)
    started = time.time()
    counts = gene_af.build_gene_af_db(
        args.out, clinvar_summary=args.clinvar, gnomad_dir=args.gnomad_dir, dbnsfp=dbnsfp,
        clinvar_release=release, threads=args.threads, genes=set(args.gene) or None,
        progress=lambda msg: print(msg, file=sys.stderr, flush=True))
    print(json.dumps({"out": str(args.out / gene_af.GENE_AF_DB_NAME), "counts": counts,
                      "seconds": round(time.time() - started)}, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
