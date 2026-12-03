"""One host serves at a time (active_host) and jobs remember their host."""
import json
import os
import time

import pytest
from fastapi.testclient import TestClient

from app import config
from app.services import active_host, job_host


@pytest.fixture
def data(tmp_path, monkeypatch):
    monkeypatch.setattr(config, "DATA_ROOT", tmp_path)
    monkeypatch.setattr(config, "HOST_ROLE", "dgm")
    monkeypatch.setitem(active_host._state, "blocked", False)
    monkeypatch.setitem(active_host._state, "claimed", False)
    monkeypatch.setitem(active_host._state, "message", "")
    return tmp_path


def record(path, **values):
    (path / "active_host.json").write_text(json.dumps(values))


def test_claim_free_own_released_and_stale(data):
    assert active_host.claim()["ok"]                              # no record
    assert active_host.read()["host"] == "dgm"
    assert active_host.claim()["ok"]                              # own record (restart)
    now = time.time()
    record(data, host="dgx", heartbeat=now - 5, released_at=now - 1)
    assert active_host.claim()["ok"]                              # released on a clean stop
    assert active_host.read()["previous_host"] == "dgx"
    record(data, host="dgx", heartbeat=now - active_host.STALE_SECONDS - 1, released_at=None)
    assert active_host.claim()["ok"]                              # heartbeat stopped


def test_other_host_serving_blocks(data, monkeypatch):
    record(data, host="dgx", machine="dgx2", heartbeat=time.time(), released_at=None)
    result = active_host.claim()
    assert not result["ok"] and result["active"]["host"] == "dgx"
    assert active_host.read()["host"] == "dgx"                    # nothing written
    assert not active_host.start()
    assert active_host.blocked()
    assert "dgx（dgx2）" in active_host.blocked_message()


def test_beat_release_and_takeover(data, monkeypatch):
    assert active_host.claim()["ok"]
    assert active_host.beat()
    record(data, host="dgx", heartbeat=time.time(), released_at=None)
    assert not active_host.beat()                                 # taken over
    active_host.release()                                         # not ours: untouched
    assert active_host.read()["released_at"] is None
    assert active_host.release(force=True)["released_at"]
    assert active_host.claim()["ok"]


def test_blocked_service_answers_503(data, monkeypatch):
    from app import main
    monkeypatch.setattr(active_host, "start", lambda: (
        active_host._set(blocked=True, message="NGS-UI 目前由 dgx 提供服務") or False))
    monkeypatch.setattr(active_host, "stop", lambda: None)
    with TestClient(main.app) as client:
        r = client.get("/api/samples")
        assert r.status_code == 503 and "dgx" in r.json()["detail"]
        page = client.get("/")
        assert page.status_code == 503 and "暫停服務" in page.text
        assert client.get("/api/healthz").status_code == 200


def test_guard_can_be_disabled(data, monkeypatch):
    monkeypatch.setenv("NGS_UI_ACTIVE_HOST_GUARD", "0")
    record(data, host="dgx", heartbeat=time.time(), released_at=None)
    assert active_host.start()
    assert not active_host.blocked()


# ------------------------------------------------------------------ job host
def test_job_host_helpers(monkeypatch):
    monkeypatch.setattr(config, "HOST_ROLE", "dgx")
    assert job_host.stamp({})["host"] == "dgx"
    assert not job_host.foreign({})                               # legacy: local
    assert not job_host.foreign({"host": "dgx"})
    assert job_host.foreign({"host": "dgm"})
    with pytest.raises(job_host.ForeignJobError, match="dgm"):
        job_host.require_local({"host": "dgm"})


def test_tertiary_job_on_other_host_is_not_failed_or_signalled(tmp_path, monkeypatch):
    from app.services import dragen_jobs
    monkeypatch.setattr(dragen_jobs, "TERTIARY_JOBS_DIR", tmp_path, raising=False)
    monkeypatch.setattr(dragen_jobs, "_job_dir", lambda jid: tmp_path / jid)
    monkeypatch.setattr(config, "HOST_ROLE", "dgx")
    (tmp_path / "j1").mkdir()
    dragen_jobs.save_state("j1", {"job_id": "j1", "state": "running", "host": "dgm"})
    (tmp_path / "j1" / "pid").write_text("999999")
    monkeypatch.setattr(dragen_jobs, "_pid_path", lambda jid: tmp_path / jid / "pid")
    assert dragen_jobs.is_running("j1")
    assert dragen_jobs.reconcile_job_state("j1")["state"] == "running"
    with pytest.raises(job_host.ForeignJobError):
        dragen_jobs.cancel_job("j1")
    dragen_jobs.save_state("j1", {"job_id": "j1", "state": "running", "host": "dgx"})
    assert not dragen_jobs.is_running("j1")                       # local and PID gone
    assert dragen_jobs.reconcile_job_state("j1")["state"] == "failed"


def test_somatic_and_prs_jobs_on_other_host_stay_active(tmp_path, monkeypatch):
    from app.services import prs, prs_jobs, somatic
    monkeypatch.setattr(config, "HOST_ROLE", "dgx")
    monkeypatch.setattr(somatic, "job_dir", lambda rid: tmp_path / "s" / rid)
    (tmp_path / "s" / "r1").mkdir(parents=True)
    old = time.time() - 600
    somatic.atomic_json(tmp_path / "s" / "r1" / "state.json",
                        {"run_id": "r1", "status": "running", "updated": old, "pid": 999999, "host": "dgm"})
    assert somatic.read_job("r1")["status"] == "running"
    monkeypatch.setattr(prs_jobs, "job_dir", lambda jid: tmp_path / "p" / jid)
    (tmp_path / "p" / "j1").mkdir(parents=True)
    prs.atomic_json(tmp_path / "p" / "j1" / "state.json",
                    {"job_id": "j1", "status": "running", "updated": old, "pid": 999999, "host": "dgm"})
    assert prs_jobs.read_job("j1")["status"] == "running"
    prs.atomic_json(tmp_path / "p" / "j1" / "state.json",
                    {"job_id": "j1", "status": "running", "updated": old, "pid": 999999, "host": "dgx"})
    assert prs_jobs.read_job("j1")["status"] == "failed"


def test_tertiary_profile_in_wrapper(tmp_path):
    from app.services import tertiary_workspace
    source = tmp_path / "n.config"
    source.write_text("params.x = 1\n")
    text = tertiary_workspace.nextflow_config(source, tmp_path / "w", "nckuh", "j", "dgx").read_text()
    assert "profiles {\n  dgx {" in text and "  dgm {" not in text
    with pytest.raises(ValueError):
        tertiary_workspace.nextflow_config(source, tmp_path / "w", "nckuh", "j", "dgx; rm")
