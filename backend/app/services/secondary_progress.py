"""Progress estimate for secondary-analysis batches started from the web page.

The secondary pipeline already writes a Nextflow execution trace per run to
``{output}/{batch}/pipeline_info/execution_trace_<time>.txt`` (one file per
attempt; a resumed run lists the earlier tasks as CACHED).  Nothing in the
run command changes; batches started before this module existed get a
progress bar too.

* A timing profile is learned from the traces of earlier finished batches on
  the shared output root (``_timing_profile.json`` next to the batch
  directories), per sequencing type: for each process, tasks per batch
  (``fixed + per_sample * n``) and seconds per task; the Nextflow wall time
  and, for WES, the QC report time.  It is refreshed in the background at
  most once an hour.
* Progress of the running attempt = expected seconds of the finished tasks
  (CACHED counts as finished) / expected seconds of all tasks, with half
  credit for tasks the pane shows as submitted but not finished.  For WES the
  QC report after Nextflow gets its own share of the bar.
* Estimates only: the first batches of a pipeline version use whatever
  earlier runs show.
"""
from __future__ import annotations

import csv
import fcntl
import json
import math
import os
import re
import threading
import time
from datetime import datetime, timedelta, timezone
from pathlib import Path

from .tertiary_progress import eta_seconds, fit_linear, parse_duration, simple_process_name

PROFILE_VERSION = 1
PROFILE_NAME = "_timing_profile.json"
RESCAN_SECONDS = 3600
MAX_BATCHES = 12            # most recent finished batches per sequencing type
RUNNING_CREDIT = 0.5
TRACE_GLOB = "execution_trace_*.txt"
OLD_BATCH_SECONDS = 2 * 86400
DEFAULT_TASK_SECONDS = 300.0
DEFAULT_NEXTFLOW = (1800.0, 900.0)   # seconds = fixed + per_sample * n
DEFAULT_QC = (60.0, 90.0)
TAIPEI_TZ = timezone(timedelta(hours=8))

_DONE = {"COMPLETED", "CACHED"}
_STOPPED = {"FAILED", "ABORTED"}
_SCREEN_RE = re.compile(r"\]\s+(?:process\s+>\s+)?(?P<name>\S.*?)\s*(?:\([^()]*\))?\s*"
                        r"(?:\[\s*\d+%\]\s*|\|\s*)(?P<done>\d+)\s+of\s+(?P<total>\d+)")
_ANSI_RE = re.compile(r"\x1b\[[0-9;?]*[ -/]*[@-~]")
_SEQ_RE = re.compile(r"--seq_type[ =]+(WES|WGS)\b")
_TIME_FORMATS = ("%Y-%m-%d %H:%M:%S.%f", "%Y-%m-%d %H:%M:%S")

_lock = threading.Lock()
_scan_thread: threading.Thread | None = None
_last_scan_try = 0.0
_trace_cache: dict[str, tuple[tuple, dict]] = {}
_max_pct: dict[tuple, float] = {}


# ---- trace parsing ------------------------------------------------------

def _process_name(row: dict) -> str:
    return simple_process_name(row.get("process") or row.get("name") or "")


def _time(value: str) -> float | None:
    text = str(value or "").strip()
    if not text or text == "-":
        return None
    if text.isdigit():                  # raw trace: epoch milliseconds
        return int(text) / 1000.0
    for fmt in _TIME_FORMATS:
        try:
            return datetime.strptime(text, fmt).timestamp()
        except ValueError:
            continue
    return None


def read_trace_rows(path: Path) -> list[dict]:
    try:
        text = Path(path).read_text(encoding="utf-8", errors="replace")
    except OSError:
        return []
    rows, header = [], None
    for line in text.splitlines():
        if not line.strip():
            continue
        cols = line.split("\t")
        if header is None:
            header = cols
            continue
        if len(cols) >= len(header) - 1:
            rows.append(dict(zip(header, cols)))
    return rows


def summarise_trace(rows: list[dict]) -> dict:
    """Per process: finished tasks, of which cached, and the mean task seconds."""
    processes: dict[str, dict] = {}
    outcome: dict[str, str] = {}
    starts, ends = [], []
    total_seconds = cached_seconds = 0.0
    for row in rows:
        name = _process_name(row)
        if not name:
            continue
        status = str(row.get("status") or "").upper()
        tag = row.get("name") or ""
        if status in _DONE:
            outcome[tag] = status
        elif status in _STOPPED:
            outcome.setdefault(tag, status)
        if status not in _DONE:
            continue
        entry = processes.setdefault(name, {"tasks": 0, "cached": 0, "seconds": 0.0, "timed": 0})
        entry["tasks"] += 1
        seconds = parse_duration(row.get("realtime") or "") or parse_duration(row.get("duration") or "")
        if seconds is not None:
            entry["seconds"] += seconds
            entry["timed"] += 1
            total_seconds += seconds
        if status == "CACHED":
            entry["cached"] += 1
            if seconds is not None:
                cached_seconds += seconds
            continue
        start = _time(row.get("start") or "") or _time(row.get("submit") or "")
        end = _time(row.get("complete") or "")
        if end is None and start is not None:
            span = parse_duration(row.get("duration") or "")
            end = start + span if span is not None else None
        if start is not None:
            starts.append(start)
        if end is not None:
            ends.append(end)
    failed = sorted(tag for tag, status in outcome.items() if status in _STOPPED)
    return {
        "processes": processes,
        "failed": failed,
        "wall": (max(ends) - min(starts)) if starts and ends else None,
        "cached_share": (cached_seconds / total_seconds) if total_seconds else 0.0,
    }


def _trace_summary(path: Path) -> dict:
    try:
        st = path.stat()
    except OSError:
        return summarise_trace([])
    key = (st.st_size, st.st_mtime_ns)
    cached = _trace_cache.get(str(path))
    if cached and cached[0] == key:
        return cached[1]
    summary = summarise_trace(read_trace_rows(path))
    _trace_cache[str(path)] = (key, summary)
    return summary


def _traces(batch_dir: Path) -> list[Path]:
    try:
        return sorted((batch_dir / "pipeline_info").glob(TRACE_GLOB), key=lambda p: p.name)
    except OSError:
        return []


def _sample_count(sheet: Path) -> int:
    try:
        with Path(sheet).open(encoding="utf-8", newline="") as handle:
            return len({(row.get("sample") or "").strip()
                        for row in csv.DictReader(handle) if (row.get("sample") or "").strip()})
    except (OSError, csv.Error):
        return 0


# ---- profile from earlier batches -----------------------------------------

def _seq_of(batch_dir: Path, jobs_dir: Path) -> str:
    try:
        seq = json.loads((jobs_dir / batch_dir.name / "launch.json").read_text(encoding="utf-8")).get("seq_type")
        if str(seq).upper() in {"WES", "WGS"}:
            return str(seq).upper()
    except (OSError, ValueError, AttributeError):
        pass
    try:
        with (batch_dir / "nextflow.log").open("rb") as handle:
            head = handle.read(65536).decode("utf-8", "replace")
        match = _SEQ_RE.search(head)
        if match:
            return match.group(1)
        if "-profile dgx_single" in head:
            return "WGS"
        if "-profile dgx " in head:
            return "WES"
    except OSError:
        pass
    for seq in ("WES", "WGS"):
        if re.search(rf"(?:^|[_-]){seq}(?:$|[_-])", batch_dir.name, re.I):
            return seq
    try:
        with (batch_dir / "samplesheet.csv").open(encoding="utf-8", newline="") as handle:
            rows = list(csv.DictReader(handle))
        if rows and "lane" in rows[0]:
            samples = {r.get("sample") for r in rows}
            return "WGS" if len(rows) > len(samples) else ""
    except (OSError, csv.Error):
        pass
    return ""


def learn_batch(batch_dir: Path, jobs_dir: Path) -> dict | None:
    """A finished batch's latest trace as a profile record, else None."""
    traces = _traces(batch_dir)
    if not traces:
        return None
    trace = traces[-1]
    try:
        trace_mtime = trace.stat().st_mtime
    except OSError:
        return None
    try:
        # The runner copies the log when Nextflow ends; a newer trace = still running.
        if (batch_dir / "nextflow.log").stat().st_mtime < trace_mtime - 5:
            return None
    except OSError:
        if time.time() - trace_mtime < OLD_BATCH_SECONDS:   # older runs: no copied log
            return None
    summary = summarise_trace(read_trace_rows(trace))
    if summary["failed"] or not summary["processes"]:
        return None
    seq = _seq_of(batch_dir, jobs_dir)
    n = _sample_count(batch_dir / "samplesheet.csv")
    if not seq or n <= 0:
        return None
    record = {
        "seq": seq, "n": n, "trace": trace.name, "when": trace_mtime,
        "processes": {name: [p["tasks"], (p["seconds"] / p["timed"]) if p["timed"] else None]
                      for name, p in summary["processes"].items()},
    }
    if summary["wall"] and summary["cached_share"] < 0.2:
        record["nextflow_seconds"] = round(summary["wall"], 1)
    try:
        qc = (batch_dir / "pipeline_info" / "report_summary.csv").stat().st_mtime - trace_mtime
        if seq == "WES" and 0 < qc < 6 * 3600:
            record["qc_seconds"] = round(qc, 1)
    except OSError:
        pass
    return record


def load_profile(jobs_dir: Path) -> dict:
    try:
        data = json.loads((Path(jobs_dir) / PROFILE_NAME).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    return data if isinstance(data, dict) and data.get("version") == PROFILE_VERSION else {}


def scan(out_root: Path, jobs_dir: Path) -> dict:
    """Read the traces of finished batches not in the profile yet; save it."""
    jobs_dir = Path(jobs_dir)
    jobs_dir.mkdir(parents=True, exist_ok=True)
    with (jobs_dir / f".{PROFILE_NAME}.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        profile = load_profile(jobs_dir) or {"version": PROFILE_VERSION, "batches": {}}
        batches = profile.setdefault("batches", {})
        try:
            dirs = [d for d in Path(out_root).iterdir() if d.is_dir() and not d.name.startswith((".", "_"))]
        except OSError:
            dirs = []
        for batch_dir in dirs:
            traces = _traces(batch_dir)
            if not traces:
                continue
            try:
                st = traces[-1].stat()
            except OSError:
                continue
            stamp = [traces[-1].name, st.st_size, st.st_mtime_ns]
            old = batches.get(batch_dir.name)
            if old and old.get("stamp") == stamp:
                continue
            record = learn_batch(batch_dir, jobs_dir)
            if record:
                record["stamp"] = stamp
                batches[batch_dir.name] = record
        profile["scanned_at"] = time.time()
        tmp = jobs_dir / f".{PROFILE_NAME}.{os.getpid()}.tmp"
        tmp.write_text(json.dumps(profile, ensure_ascii=False, indent=1, sort_keys=True), encoding="utf-8")
        os.replace(tmp, jobs_dir / PROFILE_NAME)
        return profile


def refresh_in_background(out_root: Path, jobs_dir: Path, profile: dict) -> None:
    """Rescan at most once an hour (shared by both hosts through the file)."""
    global _scan_thread, _last_scan_try
    now = time.time()
    if profile and now - float(profile.get("scanned_at") or 0) < RESCAN_SECONDS:
        return
    with _lock:
        if (_scan_thread and _scan_thread.is_alive()) or now - _last_scan_try < 300:
            return
        _last_scan_try = now

        def run():
            try:
                scan(out_root, jobs_dir)
            except Exception:  # noqa: BLE001 - progress is best effort
                pass

        _scan_thread = threading.Thread(target=run, name="secondary-progress-scan", daemon=True)
        _scan_thread.start()


def model(profile: dict, seq: str) -> dict | None:
    """Per process ``(tasks_fixed, tasks_per_sample, seconds)`` and phase times."""
    records = sorted((r for r in (profile.get("batches") or {}).values() if r.get("seq") == seq),
                     key=lambda r: float(r.get("when") or 0))[-MAX_BATCHES:]
    if not records:
        return None
    processes = {}
    for name in records[-1]["processes"]:   # the current pipeline's processes
        counts, seconds = [], None
        for record in records:
            item = record["processes"].get(name)
            if not item:
                continue
            counts.append([record["n"], item[0]])
            if item[1] is not None:
                seconds = item[1] if seconds is None else 0.5 * seconds + 0.5 * item[1]
        processes[name] = (fit_linear(counts, (0.0, 1.0)), seconds)
    known = [s for _c, s in processes.values() if s]
    fallback = sorted(known)[len(known) // 2] if known else DEFAULT_TASK_SECONDS
    processes = {name: (counts, seconds or fallback) for name, (counts, seconds) in processes.items()}
    return {
        "processes": processes, "fallback": fallback, "batches": len(records),
        "nextflow": fit_linear([[r["n"], r["nextflow_seconds"]] for r in records if r.get("nextflow_seconds")],
                               DEFAULT_NEXTFLOW),
        "qc": fit_linear([[r["n"], r["qc_seconds"]] for r in records if r.get("qc_seconds")], DEFAULT_QC),
    }


# ---- the running attempt ----------------------------------------------------

def screen_counts(screen: str) -> dict[str, tuple[int, int]]:
    """``{process: (done, submitted)}`` from Nextflow's console lines."""
    counts: dict[str, tuple[int, int]] = {}
    for line in _ANSI_RE.sub("", screen or "").splitlines():
        match = _SCREEN_RE.search(line)
        if not match:
            continue
        name = simple_process_name(match["name"])
        if name:
            counts[name] = (int(match["done"]), int(match["total"]))
    return counts


def _epoch(text: str) -> float | None:
    try:
        return datetime.strptime(str(text), "%Y-%m-%d %H:%M:%S").replace(tzinfo=TAIPEI_TZ).timestamp()
    except (TypeError, ValueError):
        return None


def estimate(info: dict, *, out_root: Path, jobs_dir: Path, screen: str = "",
             finished: str | None = None, now: float | None = None) -> dict:
    """Progress of the batch's latest attempt: pct (None = cannot tell), phase, ETA."""
    now = time.time() if now is None else now
    batch = str(info.get("batch_name") or "")
    seq = str(info.get("seq_type") or "").upper()
    started = _epoch(info.get("launched_at")) or now
    batch_dir = Path(out_root) / batch
    profile = load_profile(jobs_dir)
    refresh_in_background(out_root, jobs_dir, profile)
    shape = model(profile, seq) if seq else None
    n = _sample_count(Path(info.get("samplesheet") or "")) or _sample_count(batch_dir / "samplesheet.csv")

    trace = None
    for path in reversed(_traces(batch_dir)):
        try:
            if path.stat().st_mtime >= started - 120:
                trace = path
        except OSError:
            continue
        break
    summary = _trace_summary(trace) if trace else summarise_trace([])
    done_by = summary["processes"]
    live = screen_counts(screen)
    done_tasks = sum(p["tasks"] for p in done_by.values())

    # Expected tasks and seconds per process.
    plan: dict[str, tuple[float, float]] = {}
    if shape:
        for name, ((fixed, per), seconds) in shape["processes"].items():
            plan[name] = (max(0.0, fixed + per * max(n, 1)), seconds)
    fallback = shape["fallback"] if shape else DEFAULT_TASK_SECONDS
    for name in set(done_by) | set(live):
        tasks, seconds = plan.get(name, (0.0, None))
        seen = max(done_by.get(name, {}).get("tasks", 0), live.get(name, (0, 0))[1])
        plan[name] = (max(tasks, float(seen)), seconds or fallback)
    total_tasks = int(round(sum(t for t, _s in plan.values())))

    total = sum(t * s for t, s in plan.values())
    finished_work = sum(min(p["tasks"], plan[name][0]) * plan[name][1] for name, p in done_by.items())
    cached_work = sum(min(p["cached"], plan[name][0]) * plan[name][1] for name, p in done_by.items())
    running = {name: max(0, sub - max(done, done_by.get(name, {}).get("tasks", 0)))
               for name, (done, sub) in live.items()}
    running_work = sum(k * plan[name][1] * RUNNING_CREDIT for name, k in running.items())

    nf_share = 1.0
    qc_seconds = 0.0
    if seq == "WES" and shape:
        a, b = shape["nextflow"]
        qa, qb = shape["qc"]
        nf_seconds, qc_seconds = a + b * max(n, 1), qa + qb * max(n, 1)
        nf_share = nf_seconds / (nf_seconds + qc_seconds) if nf_seconds + qc_seconds > 0 else 1.0

    phase, label = "nextflow", "Nextflow"
    qc_log = batch_dir / "pipeline_info" / "report_summary.log"
    try:
        qc_started = trace is not None and qc_log.stat().st_mtime >= started and seq == "WES"
    except OSError:
        qc_started = False
    if finished == "done":
        phase, label = "done", "完成"
    elif trace is None:
        phase, label = "starting", "準備中（QC 預檢、Nextflow 啟動）"
    elif qc_started:
        phase, label = "qc", "QC 報表"

    pct: float | None
    base = 0.0
    failed = finished == "failed"
    if phase == "done":
        pct = 100.0
    elif phase == "starting":
        pct = 0.0 if shape else None
    elif phase == "qc":
        try:
            qc_start = trace.stat().st_mtime
        except OSError:
            qc_start = now
        frac = min(0.95, (now - qc_start) / qc_seconds) if qc_seconds > 0 else 0.5
        pct = 100.0 * (nf_share + (1 - nf_share) * frac)
    elif shape and total > 0:
        frac = min(0.99, (finished_work + running_work) / total)
        pct = 100.0 * nf_share * frac
        base = 100.0 * nf_share * min(0.99, cached_work / total)
    else:
        pct = None
    if failed:
        phase, label = "failed", "失敗"
    if pct is not None and phase != "done":
        pct = min(99.0, pct)
        key = (batch, info.get("attempt"), info.get("launched_at"))
        pct = max(pct, _max_pct.get(key, 0.0))
        _max_pct[key] = pct
    eta = None
    if pct is not None and finished is None and phase != "starting":
        eta = eta_seconds(started, pct, now=now, base_pct=base)
    current = [f"{name} {max(done, done_by.get(name, {}).get('tasks', 0))}/{sub}"
               for name, (done, sub) in live.items() if sub > max(done, done_by.get(name, {}).get("tasks", 0))]
    return {
        "pct": None if pct is None else round(pct, 1),
        "phase": phase, "phase_label": label,
        "eta_seconds": eta,
        "done_tasks": done_tasks, "total_tasks": max(total_tasks, done_tasks),
        "current": current[:3],
        "estimated_from": shape["batches"] if shape else 0,
        "samples": n,
    }
