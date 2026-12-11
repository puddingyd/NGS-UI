"""Secondary-analysis progress from the pipeline's execution traces."""
from __future__ import annotations

import os
import time
from datetime import datetime, timedelta, timezone

from app.services import secondary_progress as sp

HEADER = "task_id\thash\tnative_id\tname\tstatus\texit\tsubmit\tduration\trealtime\t%cpu"
TPE = timezone(timedelta(hours=8))


def _row(i, name, status, realtime="10m", submit="2026-11-01 10:00:00.000", duration="11m"):
    return f"{i}\taa/{i:06x}\t{i}\tNGS2:ALIGN:{name}\t{status}\t0\t{submit}\t{duration}\t{realtime}\t100%"


def _batch(root, name, samples, rows, *, finished=True, qc_after=None, trace_name="execution_trace_2026-11-01_10-00-00.txt"):
    d = root / name
    (d / "pipeline_info").mkdir(parents=True)
    (d / "samplesheet.csv").write_text(
        "sample,fastq_1,fastq_2,sex\n" + "".join(f"S{i},a,b,unknown\n" for i in range(samples)))
    trace = d / "pipeline_info" / trace_name
    trace.write_text(HEADER + "\n" + "\n".join(rows) + "\n")
    if finished:
        (d / "nextflow.log").write_text("nextflow run main.nf -profile dgx --seq_type WES\n")
        later = trace.stat().st_mtime + 10
        os.utime(d / "nextflow.log", (later, later))
    if qc_after is not None:
        qc = d / "pipeline_info" / "report_summary.csv"
        qc.write_text("x")
        t = trace.stat().st_mtime + qc_after
        os.utime(qc, (t, t))
    return d


def _past(root, name, samples):
    rows = []
    i = 0
    for _ in range(samples):
        for proc, rt in (("FQ2BAM", "30m"), ("DEEPVARIANT", "10m")):
            i += 1
            rows.append(_row(i, proc, "COMPLETED", realtime=rt))
    i += 1
    rows.append(_row(i, "MULTIQC", "COMPLETED", realtime="1m"))
    return _batch(root, name, samples, rows, qc_after=300)


def test_screen_counts_reads_old_and_new_console_lines():
    screen = (
        "[ab/123456] process > NGS2:ALIGN:PARABRICKS_FQ2BAM (S1) [ 33%] 1 of 3\n"
        "\x1b[32m[cd/654321] NGS2:CALL:DEEPVARIANT (S2) | 2 of 4\x1b[0m\n"
        "[-        ] NGS2:QC:MULTIQC -\n"
        "[ef/abcdef] NGS…ALL:HAPLOTYPECALLER (S3)   [100%] 5 of 5 ✔\n")
    assert sp.screen_counts(screen) == {
        "PARABRICKS_FQ2BAM": (1, 3), "DEEPVARIANT": (2, 4), "HAPLOTYPECALLER": (5, 5)}


def test_scan_learns_finished_batches_only(tmp_path):
    out, jobs = tmp_path / "out", tmp_path / "jobs"
    _past(out, "260101_WES", 4)
    _past(out, "260201_WES", 8)
    running = _batch(out, "260301_WES", 2, [_row(1, "FQ2BAM", "COMPLETED")], finished=False)
    failed = _batch(out, "260302_WES", 2, [_row(1, "FQ2BAM", "FAILED")])
    profile = sp.scan(out, jobs)
    assert set(profile["batches"]) == {"260101_WES", "260201_WES"}
    rec = profile["batches"]["260201_WES"]
    assert rec["seq"] == "WES" and rec["n"] == 8 and rec["processes"]["FQ2BAM"][0] == 8
    assert rec["qc_seconds"] == 300
    shape = sp.model(profile, "WES")
    (fixed, per), seconds = shape["processes"]["FQ2BAM"]
    assert abs(fixed) < 1e-6 and abs(per - 1) < 1e-6 and seconds == 1800
    # A second scan reads nothing new and keeps the records.
    assert set(sp.scan(out, jobs)["batches"]) == {"260101_WES", "260201_WES"}
    assert running.exists() and failed.exists()


def test_estimate_running_cached_qc_and_done(tmp_path):
    out, jobs = tmp_path / "out", tmp_path / "jobs"
    _past(out, "260101_WES", 4)
    _past(out, "260201_WES", 8)
    sp.scan(out, jobs)
    launched = datetime.now(TPE) - timedelta(minutes=30)
    info = {"batch_name": "260401_WES", "seq_type": "WES", "attempt": 1,
            "launched_at": launched.strftime("%Y-%m-%d %H:%M:%S")}
    # Not started yet: no trace for this attempt.
    (out / "260401_WES" / "pipeline_info").mkdir(parents=True)
    (out / "260401_WES" / "samplesheet.csv").write_text(
        "sample,fastq_1,fastq_2,sex\nA,a,b,u\nB,a,b,u\n")
    est = sp.estimate(info, out_root=out, jobs_dir=jobs)
    assert est["phase"] == "starting" and est["pct"] == 0 and est["samples"] == 2

    # Two FQ2BAM done (one cached), one DEEPVARIANT running on the pane.
    trace = out / "260401_WES" / "pipeline_info" / "execution_trace_2026-12-01_10-00-00.txt"
    trace.write_text(HEADER + "\n" + _row(1, "FQ2BAM", "CACHED") + "\n" + _row(2, "FQ2BAM", "COMPLETED") + "\n")
    screen = "[aa/000001] NGS2:ALIGN:DEEPVARIANT (A) | 0 of 1\n"
    est = sp.estimate(info, out_root=out, jobs_dir=jobs, screen=screen)
    assert est["phase"] == "nextflow"
    # Nextflow ≈80% of its work (FQ2BAM 2×1800 done, DEEPVARIANT half credit)
    # and gets 660 s of 960 s (QC 300 s) of the bar.
    assert 50 < est["pct"] < 60
    assert est["done_tasks"] == 2 and est["current"] == ["DEEPVARIANT 0/1"]
    assert est["eta_seconds"] is not None

    # QC report started after Nextflow.
    qc = out / "260401_WES" / "pipeline_info" / "report_summary.log"
    qc.write_text("qc")
    qc_est = sp.estimate(info, out_root=out, jobs_dir=jobs, screen=screen)
    assert qc_est["phase"] == "qc" and qc_est["pct"] >= est["pct"]

    done = sp.estimate(info, out_root=out, jobs_dir=jobs, finished="done")
    assert done["pct"] == 100 and done["phase"] == "done"
    failed = sp.estimate({**info, "attempt": 2}, out_root=out, jobs_dir=jobs, finished="failed")
    assert failed["phase"] == "failed" and failed["eta_seconds"] is None


def test_estimate_without_history_has_no_percent(tmp_path):
    out, jobs = tmp_path / "out", tmp_path / "jobs"
    jobs.mkdir()
    (jobs / sp.PROFILE_NAME).write_text('{"version": 1, "batches": {}, "scanned_at": %d}' % time.time())
    d = out / "260501_WGS" / "pipeline_info"
    d.mkdir(parents=True)
    (d / "execution_trace_2026-12-01_10-00-00.txt").write_text(HEADER + "\n" + _row(1, "FQ2BAM", "COMPLETED") + "\n")
    info = {"batch_name": "260501_WGS", "seq_type": "WGS",
            "launched_at": (datetime.now(TPE) - timedelta(minutes=5)).strftime("%Y-%m-%d %H:%M:%S")}
    est = sp.estimate(info, out_root=out, jobs_dir=jobs)
    assert est["pct"] is None and est["done_tasks"] == 1
