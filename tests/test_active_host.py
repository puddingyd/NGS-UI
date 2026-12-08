"""Host registry (active_host, shared/exclusive modes) and jobs remembering their host."""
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
    """Write a v10.101 single-host record (read() converts it)."""
    (path / "active_host.json").write_text(json.dumps(values))


def hosts(path):
    return active_host.read()["hosts"]


@pytest.fixture
def exclusive(monkeypatch):
    monkeypatch.setenv("NGS_UI_ACTIVE_HOST_MODE", "exclusive")


def test_exclusive_claim_free_own_released_and_stale(data, exclusive):
    assert active_host.claim()["ok"]                              # no record
    assert hosts(data)["dgm"]["machine"]
    assert active_host.claim()["ok"]                              # own record (restart)
    now = time.time()
    record(data, host="dgx", heartbeat=now - 5, released_at=now - 1)
    assert active_host.claim()["ok"]                              # released on a clean stop
    assert set(hosts(data)) == {"dgx", "dgm"}
    record(data, host="dgx", heartbeat=now - active_host.STALE_SECONDS - 1, released_at=None)
    assert active_host.claim()["ok"]                              # heartbeat stopped


def test_exclusive_other_host_serving_blocks(data, exclusive):
    record(data, host="dgx", machine="dgx2", heartbeat=time.time(), released_at=None)
    result = active_host.claim()
    assert not result["ok"]
    assert set(hosts(data)) == {"dgx"}                            # nothing written
    assert not active_host.start()
    assert active_host.blocked()
    assert "dgx（dgx2）" in active_host.blocked_message()


def test_exclusive_beat_release_and_takeover(data, exclusive):
    assert active_host.claim()["ok"]
    assert active_host.beat()
    data_now = active_host.read()
    data_now["hosts"]["dgx"] = {"host": "dgx", "machine": "dgx2", "heartbeat": time.time() + 1,
                                "started_at": time.time() + 1, "released_at": None}
    (data / "active_host.json").write_text(json.dumps(data_now))
    assert not active_host.beat()                                 # taken over
    active_host.release(host="dgx")                               # not ours: untouched
    assert hosts(data)["dgx"]["released_at"] is None
    assert active_host.release(host="dgx", force=True)["released_at"]
    assert active_host.claim()["ok"]


def test_shared_both_hosts_serve(data, monkeypatch):
    record(data, host="dgx", machine="dgx2", heartbeat=time.time(), released_at=None, version="aaa")
    assert active_host.start()
    assert not active_host.blocked()
    rows = {r["host"]: r for r in active_host.hosts_view()}
    assert rows["dgx"]["serving"] and rows["dgm"]["serving"] and rows["dgm"]["this_host"]
    assert active_host.beat()                                     # dgx serving does not stop dgm
    monkeypatch.setattr(active_host, "_VERSION", "bbb")
    active_host.claim()
    assert any("版本不同" in w for w in active_host.status()["warnings"])
    active_host.release()
    assert not {r["host"]: r for r in active_host.hosts_view()}["dgm"]["serving"]
    assert {r["host"]: r for r in active_host.hosts_view()}["dgx"]["serving"]


def test_shared_same_name_on_another_machine_blocks(data, monkeypatch):
    record(data, host="dgm", machine="othermachine", heartbeat=time.time(), released_at=None)
    assert not active_host.start()
    assert "NGS_UI_HOST" in active_host.blocked_message()
    assert hosts(data)["dgm"]["machine"] == "othermachine"        # nothing written
    active_host.release()                                         # another machine's: untouched
    assert hosts(data)["dgm"]["released_at"] is None


def test_shared_same_name_same_machine_restarts(data):
    assert active_host.claim()["ok"]
    assert active_host.claim()["ok"]                              # restart after a crash


def test_code_version_reads_git(tmp_path, monkeypatch):
    git = tmp_path / ".git"
    (git / "refs" / "heads").mkdir(parents=True)
    (git / "HEAD").write_text("ref: refs/heads/main\n")
    (git / "refs" / "heads" / "main").write_text("0123456789abcdef\n")
    monkeypatch.setattr(config, "REPO_ROOT", tmp_path)
    assert active_host.code_version() == "0123456789ab"
    (git / "refs" / "heads" / "main").unlink()
    (git / "packed-refs").write_text("# pack\nfedcba9876543210 refs/heads/main\n")
    assert active_host.code_version() == "fedcba987654"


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
    killed = []
    monkeypatch.setattr(dragen_jobs.os, "killpg", lambda *a: killed.append(a))
    assert dragen_jobs.cancel_job("j1", user="tester")             # request file, no signal
    assert not killed
    assert dragen_jobs.cancel_requested("j1")
    assert json.loads((tmp_path / "j1" / "cancel.request").read_text())["requested_on"] == "dgx"
    assert dragen_jobs.load_state("j1")["state"] == "running"     # only the worker writes state
    dragen_jobs.save_state("j1", {"job_id": "j1", "state": "done", "host": "dgm"})
    assert not dragen_jobs.cancel_job("j1")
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


def test_tertiary_worker_watches_cancel_request(tmp_path, monkeypatch):
    from app.services import dragen_jobs
    from app.workers import dragen_run
    monkeypatch.setattr(dragen_jobs, "_job_dir", lambda jid: tmp_path / jid)
    monkeypatch.setattr(dragen_run, "CANCEL_POLL_SECONDS", 0.01)
    monkeypatch.setattr(dragen_run, "_log", lambda *a, **k: None)
    (tmp_path / "j2").mkdir()
    sent = []
    monkeypatch.setattr(dragen_run.os, "getpgid", lambda pid: -1)           # not a group leader
    monkeypatch.setattr(dragen_run.os, "kill", lambda pid, sig: sent.append((pid, sig)))
    monkeypatch.setattr(dragen_run.os, "killpg", lambda *a: sent.append(("group",) + a))
    thread = dragen_run._start_cancel_watch("j2")
    time.sleep(0.05)
    assert not sent
    (tmp_path / "j2" / "cancel.request").write_text("{}")
    thread.join(2)
    assert sent == [(os.getpid(), dragen_run.signal.SIGTERM)]


def test_per_host_lock_and_slot_paths(tmp_path, monkeypatch):
    from app.services import dragen_jobs, pgx_reannotation, prs_jobs
    from app.workers import dragen_run
    monkeypatch.setattr(config, "HOST_ROLE", "dgx")
    monkeypatch.setattr(config, "DATA_ROOT", tmp_path)
    monkeypatch.setattr(dragen_jobs, "TERTIARY_JOBS_DIR", tmp_path / "t")
    monkeypatch.setattr(dragen_run, "TERTIARY_JOBS_DIR", tmp_path / "t")
    assert dragen_jobs.nextflow_cache_lock_path("nckuh").name == "dgx-nckuh.lock"
    assert prs_jobs.execution_lock_path().name == ".execution.dgx.lock"
    assert pgx_reannotation.slot_lock_path().name == "slot.dgx.lock"
    assert dragen_run._timing_profile_path().name == "_timing_profile.dgx.json"
    (tmp_path / "t").mkdir()
    (tmp_path / "t" / "_timing_profile.json").write_text(json.dumps({"version": dragen_run.tertiary_progress.PROFILE_VERSION, "kinds": {"nckuh:WES": {"x": 1}}}))
    assert "nckuh:WES" in dragen_run._load_timing_profile().get("kinds", {})   # seeded from the shared file
    handle = dragen_run._acquire_nextflow_cache_lock("dragen", blocking=False)
    try:
        assert (tmp_path / "t" / ".nextflow_locks" / "dgx-dragen.lock").is_file()
        monkeypatch.setattr(config, "HOST_ROLE", "dgm")
        other = dragen_run._acquire_nextflow_cache_lock("dragen", blocking=False)   # dgm does not wait
        dragen_run._release_nextflow_cache_lock(other)
    finally:
        dragen_run._release_nextflow_cache_lock(handle)


def test_somatic_slot_counts_only_this_host(tmp_path, monkeypatch):
    from app.services import somatic
    monkeypatch.setattr(config, "HOST_ROLE", "dgx")
    monkeypatch.setattr(config, "DATA_ROOT", tmp_path)
    job = {"sample_id": "A", "status": "running", "host": "dgm"}
    somatic.atomic_json(somatic.job_dir("a" * 32) / "state.json", job)
    local = [j for j in somatic.jobs() if j.get("status") in somatic.ACTIVE and not job_host.foreign(j)]
    assert local == []
    assert somatic.active_ids() == {"A"}                          # sample stays locked on both hosts


def test_offline_host_refuses_downloads(data, monkeypatch):
    from app import main
    from app.auth import current_user
    monkeypatch.setattr(config, "HOST_OFFLINE", True)
    monkeypatch.setattr(active_host, "start", lambda: True)
    monkeypatch.setattr(active_host, "stop", lambda: None)
    main.app.dependency_overrides[current_user] = lambda: {"username": "t", "role": "admin"}
    try:
        with TestClient(main.app) as client:
            r = client.post("/api/dragen/litvar2/update")
            assert r.status_code == 409 and "沒有對外網路" in r.json()["detail"]
            r = client.post("/api/references/hpo/update")
            assert r.status_code == 409 and "dgm" in r.json()["detail"]
    finally:
        main.app.dependency_overrides.clear()
