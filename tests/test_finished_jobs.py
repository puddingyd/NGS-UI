"""Finished background jobs are read once, then skipped by the active-sample check."""
import json
import os
import time

import pytest

from app import config
from app.services import dragen_jobs, finished_jobs, pgx_reannotation, prs_jobs, somatic


@pytest.fixture
def jobs_root(tmp_path, monkeypatch):
    finished_jobs.forget()
    monkeypatch.setattr(config, "DATA_ROOT", tmp_path)
    monkeypatch.setattr(dragen_jobs, "TERTIARY_JOBS_DIR", tmp_path / "jobs" / "tertiary")
    monkeypatch.setattr(dragen_jobs, "LEGACY_DRAGEN_JOBS_DIR", tmp_path / "jobs" / "dragen")
    yield tmp_path / "jobs" / "tertiary"
    finished_jobs.forget()


def _write(path, state, age=0):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(state), encoding="utf-8")
    if age:
        old = time.time() - age
        os.utime(path, (old, old))


def _count_reads(monkeypatch):
    reads = []
    original = dragen_jobs._read_state_file

    def counting(path):
        reads.append(path.parent.name)
        return original(path)
    monkeypatch.setattr(dragen_jobs, "_read_state_file", counting)
    return reads


def test_finished_jobs_are_not_read_again(jobs_root, monkeypatch):
    for i in range(3):
        _write(jobs_root / f"old-{i}" / "state.json",
               {"state": "done", "sample_id": f"DONE{i}"}, age=3600)
    _write(jobs_root / "new-1" / "state.json", {"state": "queued", "sample_id": "S1-nckuh",
                                               "samples": [{"sample_id": "S1-nckuh", "source_sample_id": "S1"}]})
    reads = _count_reads(monkeypatch)

    assert dragen_jobs.active_sample_ids() == {"S1-nckuh", "S1"}
    assert sorted(reads) == ["new-1", "old-0", "old-1", "old-2"]

    reads.clear()
    assert dragen_jobs.active_sample_ids() == {"S1-nckuh", "S1"}
    assert reads == ["new-1"]


def test_recently_finished_job_is_still_read(jobs_root, monkeypatch):
    # A worker may write "running" just after something marked the job failed.
    state = jobs_root / "j1" / "state.json"
    _write(state, {"state": "failed", "sample_id": "A"})
    assert dragen_jobs.active_sample_ids() == set()
    _write(state, {"state": "queued", "sample_id": "A"})
    assert dragen_jobs.active_sample_ids() == {"A"}


def test_running_job_needs_a_live_worker(jobs_root, monkeypatch):
    _write(jobs_root / "j1" / "state.json", {"state": "running", "sample_id": "A"})
    monkeypatch.setattr(dragen_jobs, "is_running", lambda job_id: False)
    assert dragen_jobs.active_sample_ids() == set()
    monkeypatch.setattr(dragen_jobs, "is_running", lambda job_id: job_id == "j1")
    assert dragen_jobs.active_sample_ids() == {"A"}


def test_active_check_does_not_write(jobs_root, monkeypatch):
    # Orphans are marked failed by list_jobs(), not by this read-only check.
    state = jobs_root / "j1" / "state.json"
    _write(state, {"state": "running", "sample_id": "A"})
    before = state.read_text()
    assert dragen_jobs.active_sample_ids() == set()
    assert state.read_text() == before


def test_somatic_prs_and_pgx_skip_finished_jobs(jobs_root, monkeypatch):
    _write(somatic.job_dir("a" * 32) / "state.json",
           {"sample_id": "SOM", "status": "running", "host": "other"})
    _write(somatic.job_dir("b" * 32) / "state.json",
           {"sample_id": "OLD", "status": "done"}, age=3600)
    _write(prs_jobs.job_dir("c" * 32) / "state.json",
           {"sample_id": "PRS", "source_sample_id": "PRS0", "status": "queued", "host": "other"})
    _write(prs_jobs.job_dir("d" * 32) / "state.json",
           {"sample_id": "OLD", "source_sample_id": "OLD", "status": "failed"}, age=3600)
    _write(pgx_reannotation.job_dir("e" * 32) / "state.json",
           {"job_id": "e" * 32, "sample_id": "PGX", "source_sample_id": "PGX0", "status": "done"}, age=3600)

    assert somatic.active_ids() == {"SOM"}
    assert prs_jobs.active_ids() == {"PRS", "PRS0"}
    assert pgx_reannotation.active_ids() == set()

    remembered = {name for names in finished_jobs._finished.values() for name in names}
    assert remembered == {"b" * 32, "d" * 32, "e" * 32}


def test_pgx_dead_worker_is_not_active_and_not_remembered(jobs_root):
    # job_status() reports it failed without writing; the file still says running.
    _write(pgx_reannotation.job_dir("f" * 32) / "state.json",
           {"job_id": "f" * 32, "sample_id": "PGX", "source_sample_id": "PGX0",
            "status": "running", "created": time.time() - 3600}, age=3600)
    assert pgx_reannotation.active_ids() == set()
    assert not any(finished_jobs._finished.values())
