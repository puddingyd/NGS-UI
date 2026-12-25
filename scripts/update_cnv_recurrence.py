#!/usr/bin/env python3
"""Add / refresh / remove cases in the in-house CNV frequency table (院內頻率).

Only NCKUH WES cases (YYW／YYWE, not ``…T``) whose secondary analysis ran after
the 2026-11-30 alt-aware fix, with gCNV and the tertiary CNV table rebuilt from
that BAM, are counted.  Cases are kept in two reagent groups (old／new); each
group is shown on the case pages once it has 100 patients.  Tertiary analysis
updates the table by itself; this script backfills and inspects it.  Safe to
run repeatedly — unchanged cases are skipped.

    set -a; . "$(systemctl show -p EnvironmentFiles --value ngs-ui | cut -d' ' -f1)"; set +a
    "$NGS_UI_VENV_PYTHON" scripts/update_cnv_recurrence.py --all --dry-run   # what would change
    "$NGS_UI_VENV_PYTHON" scripts/update_cnv_recurrence.py --all             # scan every case
    "$NGS_UI_VENV_PYTHON" scripts/update_cnv_recurrence.py --sample 26WE0150-nckuh
    "$NGS_UI_VENV_PYTHON" scripts/update_cnv_recurrence.py --remove 26WE0150-nckuh
    "$NGS_UI_VENV_PYTHON" scripts/update_cnv_recurrence.py --list            # cases in the table

``--all``／``--sample`` also write a TSV of every case scanned (counted or the
reason it was skipped, reagent, batch, secondary BAM／gCNV and tertiary CNV
table times) to ``NGS_UI_HOME/cnv_recurrence/cases_<time>.tsv`` (``--report``).
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter
from datetime import datetime
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "backend"))

from app import config  # noqa: E402
from app.services import cnv_recurrence as cr  # noqa: E402
from app.services.acmg_engine.recurrence import load_roster  # noqa: E402


def _progress(index: int, total: int, sample_id: str) -> None:
    if index == 1 or index % 50 == 0 or index == total:
        print(f"[{index}/{total}] {sample_id}", file=sys.stderr, flush=True)


OUT_OF_SCOPE = "檢體編號不在納入範圍（只收 YYW／YYWE）"


def _when(ts) -> str:
    return datetime.fromtimestamp(ts, cr.TAIPEI).strftime("%Y-%m-%d %H:%M") if ts else ""


def write_case_report(path: Path, cases: dict, summary: dict) -> None:
    """One row per scanned case: category, sample, reagent, batch and file times (Taipei)."""
    added = set(summary.get("added", [])) | set(summary.get("updated", []))
    reasons = Counter(c["reason"] for c in cases.values() if c["status"] != "ok")
    order = {r: i for i, (r, _) in enumerate(reasons.most_common())}
    order[OUT_OF_SCOPE] = len(order) + 1

    def category(sid, c):
        if c["status"] == "ok":
            return "納入（新加入）" if sid in added else "納入（已在表內）"
        return c["reason"]

    def sort_key(item):
        sid, c = item
        rank = -1 if c["status"] == "ok" else order.get(c["reason"], len(order))
        return (rank, category(sid, c), c.get("reagent") or "", sid)

    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["category", "sample_id", "reagent", "batch",
                         "secondary_bam", "secondary_gcnv", "tertiary_cnv_tsv"])
        for sid, c in sorted(cases.items(), key=sort_key):
            writer.writerow([category(sid, c), sid, cr.REAGENT_LABEL.get(c.get("reagent"), ""),
                             c.get("batch") or "", _when(c.get("bam_mtime")),
                             _when(c.get("gcnv_mtime")), _when(c.get("tertiary_mtime"))])


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="Maintain the in-house CNV frequency table")
    ap.add_argument("--root", type=Path, default=Path(config.PIPELINE_OUT_ROOT))
    ap.add_argument("--db", type=Path, default=Path(config.CNV_RECURRENCE_DB))
    ap.add_argument("--sample", action="append", default=[])
    ap.add_argument("--remove", action="append", default=[])
    ap.add_argument("--all", action="store_true", help="scan every case and drop cases that no longer qualify")
    ap.add_argument("--force", action="store_true", help="re-read cases even when unchanged")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--list", action="store_true", help="print the cases in the table (TSV) and exit")
    ap.add_argument("--verbose", action="store_true", help="list skipped cases and their reasons")
    ap.add_argument("--report", type=Path, default=None,
                    help="TSV of every scanned case (default NGS_UI_HOME/cnv_recurrence/cases_<time>.tsv)")
    args = ap.parse_args(argv)
    if args.list:
        if not args.db.is_file():
            print(f"頻率表還沒建立：{args.db}", file=sys.stderr)
            return 1
        store = cr.CnvRecurrence(args.db, readonly=True)
        try:
            rows = store.listing()
            patients = store.group_patients()
        finally:
            store.close()
        print("sample_id\treagent\tpatient\tsegments\tupdated_at")
        for row in rows:
            print("\t".join(str(v) for v in row))
        for group in cr.REAGENT_GROUPS:
            print(f"# {cr.REAGENT_LABEL[group]}：{patients.get(group, 0)} 位病人", file=sys.stderr)
        return 0
    if not (args.all or args.sample or args.remove):
        ap.error("give --all, --sample, --remove or --list")
    roster = (load_roster() or {}) if (args.all or args.sample) else None
    summary = cr.update_locked(
        (None if args.all else args.sample) if (args.all or args.sample) else [],
        remove=args.remove, db=args.db, root=args.root, prune=args.all,
        force=args.force, dry_run=args.dry_run, roster=roster, progress=_progress)
    skipped = summary.get("skipped", {})
    reasons = Counter(skipped.values())
    patients = summary.get("patients") or {}
    report = {
        "dry_run": args.dry_run,
        "since": cr.SINCE_TEXT,
        "added": len(summary.get("added", [])),
        "updated": len(summary.get("updated", [])),
        "unchanged": len(summary.get("unchanged", [])),
        "removed": summary.get("removed", []),
        "skipped": dict(reasons.most_common()),
        "patients": patients,
    }
    if args.verbose:
        report["skipped_cases"] = skipped
    print(json.dumps(report, ensure_ascii=False, indent=2))
    cases = summary.get("cases") or {}
    if cases:
        path = args.report or (Path(config.NGS_UI_HOME) / "cnv_recurrence"
                               / f"cases_{datetime.now(cr.TAIPEI):%Y%m%d_%H%M%S}.tsv")
        write_case_report(path, cases, summary)
        print(f"各檢體清單：{path}", file=sys.stderr)
    for group in cr.REAGENT_GROUPS:
        n = patients.get(group, 0)
        state = "畫面會顯示" if n >= cr.MIN_PATIENTS + 1 else f"未滿 {cr.MIN_PATIENTS} 人，畫面不顯示"
        print(f"{cr.REAGENT_LABEL[group]}：{n} 位病人（{state}）", file=sys.stderr)
    if args.dry_run:
        print("（dry run：沒有寫入；上面是寫入後會有的人數）", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
