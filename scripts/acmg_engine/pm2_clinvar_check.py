#!/usr/bin/env python3
"""Check PM2 limits on every ClinVar P/LP and B/LB variant (v10.114; recessive genes v10.129).

    "$NGS_UI_VENV_PYTHON" scripts/acmg_engine/pm2_clinvar_check.py
    "$NGS_UI_VENV_PYTHON" scripts/acmg_engine/pm2_clinvar_check.py --min-stars 1 --limit 3e-6
    "$NGS_UI_VENV_PYTHON" scripts/acmg_engine/pm2_clinvar_check.py --inheritance recessive

"$NGS_UI_VENV_PYTHON" is the service Python (hosts/<host>.env); load it first:
    set -a; . "$NGS_UI_HOME/hosts/dgm.env"; set +a

--inheritance recessive checks the recessive-only genes (OMIM AR only) with the
pm2_rec_* rule variants (a PM2_Supporting band above 0.02 %) and af_v2_fallback
(gnomAD 2.1.1 exomes only when gnomAD 4.1 has no value).

For the dominant genes (OMIM inheritance all dominant / X-linked) it looks up
the gnomAD frequency of each ClinVar variant (as build_gene_af.py does) and
counts, for the current rulebook and each PM2 rule variant of the validation
(pm2_ad*, imprinted*), how many P/LP and B/LB variants get PM2.  Output in
--out (default NGS_UI_HOME/acmg_validation/pm2_clinvar_<time>/): report.md,
summary.json, variants.tsv (ClinVar variants only, no case data).  Read-only;
about 10–30 minutes.  Needs ``bcftools``, ``tabix`` and the service's Python
(OMIM inheritance).
"""
from __future__ import annotations

import argparse
import shutil
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "backend"))

from app import config  # noqa: E402
from app.services.acmg_engine import pm2_clinvar, runner, validation  # noqa: E402
from app.services.acmg_engine.engine import load_rulebook  # noqa: E402

PIPELINE_TERTIARY = Path("/home/pipeline/reference/hg38/tertiary")


def rule_books(extra_limits: list[float], inheritance: str = "dominant") -> dict[str, dict]:
    base = load_rulebook()
    books = {"current": base}
    prefixes = ("pm2_rec", "af_v2_fallback") if inheritance == "recessive" else ("pm2_ad", "imprinted",
                                                                                 "af_v2_fallback")
    for name, override in validation.RULE_VARIANTS.items():
        if name.startswith(prefixes):
            books[name] = validation.merge_rulebook(base, override)
    for limit in extra_limits:
        if inheritance == "recessive":
            books[f"pm2_rec_{limit:g}"] = validation.merge_rulebook(
                base, {"frequency": {"recessive_supporting": {"enabled": True, "max": limit, "cap": 0.001}}})
        else:
            books[f"pm2_ad{limit:g}"] = validation.merge_rulebook(base, {"frequency": {"pm2_ad_like_max": limit}})
    return books


def main(argv=None) -> int:
    refs_dir = Path(config.ACMG_REFS_DIR)
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--clinvar", type=Path, default=refs_dir / "raw" / "variant_summary.txt.gz")
    ap.add_argument("--gnomad-dir", type=Path, default=PIPELINE_TERTIARY / "gnomad")
    ap.add_argument("--dbnsfp", type=Path, action="append", default=None,
                    help="dbNSFP file (repeatable; default: the pipeline's 4.9c and 5.3a)")
    ap.add_argument("--min-stars", type=int, default=2, help="ClinVar review stars (default 2)")
    ap.add_argument("--limit", type=float, action="append", default=[],
                    help="extra PM2 limit to compare (repeatable; with --inheritance recessive the top of "
                         "the Supporting band)")
    ap.add_argument("--inheritance", choices=("dominant", "recessive"), default="dominant")
    ap.add_argument("--refs-dir", type=Path, default=None)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--out", type=Path, default=None)
    args = ap.parse_args(argv)
    for tool in ("bcftools", "tabix"):
        if not shutil.which(tool):
            raise SystemExit(f"找不到 {tool}")
    if not args.clinvar.is_file():
        raise SystemExit(f"找不到 ClinVar variant_summary：{args.clinvar}")
    dbnsfp = args.dbnsfp or [PIPELINE_TERTIARY / "dbnsfp" / "dbNSFP4.9c_with_pknn_grch38.gz",
                             PIPELINE_TERTIARY / "dbnsfp" / "dbNSFP5.3a_with_pknn_grch38.gz"]
    missing = [str(p) for p in dbnsfp if not Path(p).is_file()]
    if missing:
        print(f"警告：找不到 dbNSFP {missing}，略過", file=sys.stderr)
    dbnsfp = [p for p in dbnsfp if Path(p).is_file()]
    if runner.omim_status() == "unavailable":
        raise SystemExit("讀不到 OMIM 遺傳模式（請用 ngs-ui 服務的 Python 與環境）")
    out = args.out or Path(config.NGS_UI_HOME) / "acmg_validation" / f"pm2_clinvar_{time.strftime('%Y%m%d-%H%M%S')}"
    books = rule_books(args.limit, args.inheritance)
    result = pm2_clinvar.run(
        variant_summary=args.clinvar, gnomad_dir=args.gnomad_dir, dbnsfp=dbnsfp, out_dir=out,
        refs=runner.open_references(args.refs_dir), moi_fn=runner.omim_moi, books=books,
        imprinted=set(validation.IMPRINTED_GENES), min_stars=args.min_stars, threads=args.threads,
        progress=lambda msg: print(msg, file=sys.stderr, flush=True), inheritance=args.inheritance)
    print((out / "report.md").read_text(encoding="utf-8"))
    print(f"輸出：{out}（{result['meta']['seconds']} 秒）", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
