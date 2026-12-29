#!/usr/bin/env python3
"""Run the ACMG rule engine for one or more cases (plan §5.2, step 4).

Writes ``08_postprocessing/{LIS_ID}.snv_acmg_engine.sqlite`` from the case's
review TSV.  The tertiary post-processing calls the first form on the staged
case; the second form backfills cases that are already published::

    # one staged case (post-processing)
    build_engine_results.py --review R.tsv --out O.sqlite --sample SID --test-type WES

    # published cases (backfill); stale/missing only unless --force
    build_engine_results.py --all --dry-run
    build_engine_results.py --all            # 4 cases at a time (--jobs)
    build_engine_results.py --sample 24WE0001-nckuh --force

A result is stale when the review TSV, reference tables, engine code or
rulebook changed.  Changes in the WES recurrence table or OMIM inheritance do
not mark it stale; run with ``--force`` after a large recurrence update.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "backend"))

from app.services.acmg_engine import runner  # noqa: E402


def _count_reasons(skipped: dict) -> dict:
    counts: dict[str, int] = {}
    for reason in skipped.values():
        counts[reason] = counts.get(reason, 0) + 1
    return counts


def _acquire_sample_lock(sample_id: str):
    """Same non-blocking lock file the tertiary worker uses (dragen_run).

    Re-implemented here so the backfill needs only the standard library and
    does not import the web stack (fastapi) through dragen_run.
    """
    import fcntl
    import os
    from app import config

    lock_dir = config.TERTIARY_JOBS_DIR / ".sample_locks"
    lock_dir.mkdir(parents=True, exist_ok=True)
    handle = (lock_dir / f"{sample_id}.lock").open("a+", encoding="utf-8")
    try:
        fcntl.flock(handle.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError as exc:
        handle.close()
        raise RuntimeError(f"三級分析正在處理 {sample_id}") from exc
    handle.seek(0)
    handle.truncate()
    handle.write(f"pid={os.getpid()} acmg_engine_backfill\n")
    handle.flush()
    return handle


def _release_sample_lock(handle) -> None:
    import fcntl

    try:
        fcntl.flock(handle.fileno(), fcntl.LOCK_UN)
    finally:
        handle.close()


def process_case(sid: str, *, force: bool, dry_run: bool, refs, recurrence, probands=None) -> tuple[str, str, str]:
    """(status, sample, text): built / current / skipped / failed, with the reason or a summary line."""
    case = runner.case_inputs(sid)
    if not case["review"].is_file():
        return "skipped", sid, "沒有 review TSV"
    if not force and runner.is_current(case["existing"], case["review"], refs):
        return "current", sid, ""
    if dry_run:
        return "built", sid, ""
    try:
        lock = _acquire_sample_lock(sid)
    except RuntimeError as exc:
        return "skipped", sid, str(exc)
    try:
        stats = runner.build_case(review_tsv=case["review"], out=case["out"], sample_id=sid,
                                  test_type=case["test_type"], refs=refs,
                                  recurrence=recurrence, mrn=case["mrn"], probands=probands,
                                  spliceai_fill=case["research_only"],
                                  spliceai_cache_from=case["existing"])
    except Exception as exc:  # noqa: BLE001 — report and continue with the next case
        return "failed", sid, f"{type(exc).__name__}: {exc}"
    finally:
        _release_sample_lock(lock)
    text = f"{stats['variants']} variants, {stats['seconds']}s"
    t = stats.get("timings") or {}
    if t:
        text += f"（讀檔 {t['read']}、SpliceAI {t['spliceai']}、WES 次數 {t['recurrence']}、評分與寫檔 {t['evaluate']}）"
    if stats.get("spliceai_filled"):
        text += f", SpliceAI 補 {stats['spliceai_filled']} 列"
    if stats.get("spliceai_cached"):
        text += f"（{stats['spliceai_cached']} 個位點用上次存的分數，不重查）"
    return "built", sid, text


_WORKER: dict = {}


def _worker_init(refs_dir, recurrence_db) -> None:
    """Each worker process opens its own tables (SQLite handles cannot be shared)."""
    _WORKER.update(refs=runner.open_references(refs_dir), recurrence=runner.open_recurrence(recurrence_db),
                   probands=runner.open_probands())


def _worker_case(sid: str, force: bool, dry_run: bool) -> tuple[str, str, str]:
    try:
        return process_case(sid, force=force, dry_run=dry_run, **_WORKER)
    except Exception as exc:  # noqa: BLE001
        return "failed", sid, f"{type(exc).__name__}: {exc}"


def backfill(sample_ids, *, force: bool, dry_run: bool, jobs: int = 1, refs_dir=None, recurrence_db=None) -> dict:
    report = {"built": [], "current": [], "skipped": {}, "failed": {}}
    total = len(sample_ids)

    def add(index: int, result: tuple[str, str, str]) -> None:
        status, sid, text = result
        if status in ("built", "current"):
            report[status].append(sid)
        else:
            report[status][sid] = text
        if (status == "built" and text) or status == "failed":
            label = "失敗：" if status == "failed" else ""
            print(f"[{index}/{total}] {sid}: {label}{text}", file=sys.stderr, flush=True)
        elif index % 25 == 0 or index == total:
            print(f"[{index}/{total}]", file=sys.stderr, flush=True)

    if jobs <= 1 or total <= 1:
        _worker_init(refs_dir, recurrence_db)
        try:
            for index, sid in enumerate(sample_ids, 1):
                add(index, _worker_case(sid, force, dry_run))
        finally:
            if _WORKER.get("recurrence") is not None:
                _WORKER["recurrence"].close()
            _WORKER.clear()
        return report
    from concurrent.futures import ProcessPoolExecutor, as_completed
    with ProcessPoolExecutor(max_workers=min(jobs, total), initializer=_worker_init,
                             initargs=(refs_dir, recurrence_db)) as pool:
        futures = [pool.submit(_worker_case, sid, force, dry_run) for sid in sample_ids]
        try:
            for index, future in enumerate(as_completed(futures), 1):
                add(index, future.result())
        except BaseException:
            pool.shutdown(wait=False, cancel_futures=True)
            raise
    return report


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--review", type=Path, help="review TSV of one staged case")
    ap.add_argument("--out", type=Path, help="output sqlite for --review")
    ap.add_argument("--sample", action="append", default=[])
    ap.add_argument("--all", action="store_true", help="every published case")
    ap.add_argument("--test-type", default="", help="WES or WGS (with --review)")
    ap.add_argument("--mrn", default="", help="patient MRN (with --review; used to exclude the patient)")
    ap.add_argument("--research-only", action="store_true",
                    help="with --review: look up SpliceAI for rows without SPLICEAI_MAX")
    ap.add_argument("--refs-dir", type=Path, default=None)
    ap.add_argument("--recurrence-db", type=Path, default=None)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--jobs", type=int, default=4, help="cases computed at the same time (default 4)")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--allow-no-omim", action="store_true",
                    help="build even when OMIM inheritance cannot be read (recessive rules skipped)")
    args = ap.parse_args(argv)

    omim = runner.omim_status()
    if omim != "loaded" and not args.review and not args.dry_run and not args.allow_no_omim:
        print(f"讀不到 OMIM 遺傳模式（{sys.executable}）。這樣算出的結果會漏掉隱性遺傳規則，"
              "所以停止。請改用 ngs-ui 服務的 Python 執行（它裝有 openpyxl），"
              "或確認 OMIM.xlsx／omim.sqlite 存在；確定要略過請加 --allow-no-omim。", file=sys.stderr)
        return 2

    started = time.time()
    refs = runner.open_references(args.refs_dir)
    recurrence = runner.open_recurrence(args.recurrence_db)
    try:
        if args.review:
            if not args.out or len(args.sample) != 1:
                ap.error("--review needs --out and exactly one --sample")
            test_type = "WGS" if args.test_type.upper() in ("WGS", "TITAN-WGS") else "WES"
            published = None
            if args.research_only:
                try:   # post-processing writes into staging: reuse the published file's SpliceAI scores
                    published = runner.case_inputs(args.sample[0])["existing"]
                except Exception:  # noqa: BLE001 — only an optimisation
                    published = None
            stats = runner.build_case(review_tsv=args.review, out=args.out, sample_id=args.sample[0],
                                      test_type=test_type, refs=refs, recurrence=recurrence, mrn=args.mrn,
                                      spliceai_fill=args.research_only, spliceai_cache_from=published)
            print(f"[acmg-engine] sample={stats['sample_id']} variants={stats['variants']} "
                  f"seconds={stats['seconds']} "
                  f"steps={','.join(f'{k}:{v}' for k, v in stats['timings'].items())} tables={','.join(stats['reference_tables']) or 'none'} "
                  f"omim={stats['omim']} "
                  f"classes={json.dumps(stats['classes'], ensure_ascii=False)}", flush=True)
            return 0
        if not (args.all or args.sample):
            ap.error("give --review, --sample or --all")
        from app.services import sample_layout
        sample_ids = sorted(set(sample_layout.iter_sample_ids())) if args.all else args.sample
        report = backfill(sample_ids, force=args.force, dry_run=args.dry_run, jobs=args.jobs,
                          refs_dir=args.refs_dir, recurrence_db=args.recurrence_db)
    finally:
        if recurrence is not None:
            recurrence.close()
    print(json.dumps({
        "dry_run": args.dry_run,
        "built": len(report["built"]),
        "current": len(report["current"]),
        "skipped": _count_reasons(report["skipped"]),
        "failed": report["failed"],
        "reference_tables": sorted(refs.available),
        "omim": omim,
        "python": sys.executable,
        "seconds": round(time.time() - started),
    }, ensure_ascii=False, indent=2))
    return 1 if report["failed"] else 0


if __name__ == "__main__":
    sys.exit(main())
