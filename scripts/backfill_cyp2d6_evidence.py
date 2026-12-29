#!/usr/bin/env python3
"""補讀既有個案的 CYP2D6 BAM 證據（PGx 區「BAM 證據」提示）。

Only DRAGEN cases whose platform and DRAGEN CYP2D6 calls differ are read (three
samtools calls on the DRAGEN BAM each).  The evidence goes to
``08_postprocessing/{LIS}.cyp2d6_evidence.json``; calls, reviewer choices and
the pipeline's 00-07 files are not touched.  Cases already read from the same
BAM are skipped, so the script can be stopped and run again.  New tertiary runs
do this by themselves.

    set -a; . "$(systemctl show -p EnvironmentFiles --value ngs-ui | cut -d' ' -f1)"; set +a
    "$NGS_UI_VENV_PYTHON" scripts/backfill_cyp2d6_evidence.py --all --dry-run
    "$NGS_UI_VENV_PYTHON" scripts/backfill_cyp2d6_evidence.py --all
    "$NGS_UI_VENV_PYTHON" scripts/backfill_cyp2d6_evidence.py --sample 26T01086-dragen
"""
from __future__ import annotations

import argparse
import sys
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "backend"))

from app.services import cyp2d6_check as check  # noqa: E402
from app.services import dragen_jobs, sample_layout  # noqa: E402


def handle(sample_id: str, *, dry_run: bool, force: bool, active: set[str]) -> tuple[str, str]:
    try:
        if not check.needs_evidence(sample_id):
            return "not_needed", ""
        if sample_id in active:
            return "running", "三級分析進行中，完成後會自動讀取"
        if dry_run:
            if check.dragen_bam(sample_id) is None:
                return "failed", "找不到 DRAGEN BAM 或索引"
            return ("current" if check.read_record(sample_id)[0] and not force else "to_read"), ""
        return check.update_sample(sample_id, force=force), ""
    except Exception as exc:  # noqa: BLE001 — report and go on with the next case
        return "failed", str(exc)


LABELS = {"written": "已讀取", "current": "先前已讀取", "to_read": "需要讀取",
          "not_needed": "不需要（非 DRAGEN、沒有 PGx 或 CYP2D6 沒有不一致）",
          "running": "分析中略過", "failed": "失敗"}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    which = ap.add_mutually_exclusive_group(required=True)
    which.add_argument("--all", action="store_true", help="every case in the tertiary output")
    which.add_argument("--sample", nargs="+", metavar="ID")
    ap.add_argument("--dry-run", action="store_true", help="only count, read no BAM")
    ap.add_argument("--force", action="store_true", help="read again even when up to date")
    ap.add_argument("--jobs", type=int, default=4, help="cases at a time (default 4)")
    args = ap.parse_args(argv)

    samples = sorted(set(sample_layout.iter_sample_ids())) if args.all else args.sample
    active = set(dragen_jobs.active_sample_ids())
    counts: Counter = Counter()
    with ThreadPoolExecutor(max_workers=max(1, args.jobs)) as pool:
        futures = {pool.submit(handle, sid, dry_run=args.dry_run, force=args.force, active=active): sid
                   for sid in samples}
        for index, future in enumerate(as_completed(futures), 1):
            status, message = future.result()
            counts[status] += 1
            if message:
                print(f"{futures[future]}: {LABELS[status]}：{message}", flush=True)
            if index % 100 == 0 or index == len(samples):
                print(f"[{index}/{len(samples)}]", file=sys.stderr, flush=True)
    for key, label in LABELS.items():
        if counts[key]:
            print(f"{label}：{counts[key]}")
    return 1 if counts["failed"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
