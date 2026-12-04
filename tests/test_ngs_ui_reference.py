"""scripts/ngs_ui_reference.py: relocate biotools, check settings, sync hosts."""
import importlib.util
import json
import os
import shutil
import sqlite3
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
pytestmark = pytest.mark.skipif(shutil.which("rsync") is None, reason="needs rsync")


@pytest.fixture
def tool(monkeypatch):
    spec = importlib.util.spec_from_file_location("ngs_ui_reference", ROOT / "scripts" / "ngs_ui_reference.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    monkeypatch.setattr(module, "running_jobs", lambda: [])
    monkeypatch.setattr(module, "active_services", lambda: [])
    return module


def write(path, text="x", mtime=None):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    if mtime:
        os.utime(path, (mtime, mtime))
    return path


def old_tree(base):
    old = base / "home_n" / "NGS_UI" / "biotools"
    write(old / "genebe" / "genebe_hg38.tsv.gz", "db", mtime=1_700_000_000)
    write(old / "cds_combined.bed", "chr1\t1\t2\n")
    write(old / "inhouse_af" / "inhouse_af.hg38.vcf.gz", "af")
    write(old / "inhouse_af" / "inhouse_af.hg38.vcf.gz.tbi", "tbi")
    write(old / "inhouse_af" / "per_sample" / "a.tsv", "build")
    write(old / "inhouse_af" / "_cmp_run1" / "counts.sqlite", "build")
    write(old / "dbnsfp" / "x.gz", "retired")
    write(old / "AnnotSV" / "bin" / "AnnotSV", "retired")
    return old


def test_relocate_renames_keeps_times_rewrites_prs_and_rolls_back(tool, tmp_path):
    old = old_tree(tmp_path)
    home = tmp_path / "datalake" / "NGS_UI"
    write(home / "data" / "prs_config.json",
          json.dumps({"multi_model_dir": f"{home}/biotools/prs/multi_v1", "other": "/x/biotoolsy"}))
    new = tmp_path / "ref" / "hg38" / "ngs_ui"
    new.parent.mkdir(parents=True)
    assert tool.relocate(home, old, new, apply=False, force=False) == 0
    assert not new.exists()
    tool.relocate(home, old, new, apply=True, force=False)
    assert (new / "genebe" / "genebe_hg38.tsv.gz").stat().st_mtime == 1_700_000_000
    assert (new / "inhouse_af" / "per_sample" / "a.tsv").exists()
    assert sorted(p.name for p in old.iterdir()) == ["AnnotSV", "dbnsfp"]
    assert json.loads((home / "data" / "prs_config.json").read_text())["multi_model_dir"] == \
        f"{new}/prs/multi_v1"
    assert (new / tool.MARKER).exists()
    with pytest.raises(SystemExit):
        tool.relocate(home, old, new, apply=True, force=False)       # already relocated
    tool.rollback(new, apply=True, force=False)
    assert (old / "cds_combined.bed").exists() and not (new / "cds_combined.bed").exists()
    assert "home_n" not in (home / "data" / "prs_config.json").read_text()
    assert f"{home}/biotools/prs" in (home / "data" / "prs_config.json").read_text()


def test_relocate_refuses_while_services_run(tool, tmp_path, monkeypatch):
    old = old_tree(tmp_path)
    monkeypatch.setattr(tool, "active_services", lambda: ["ngs-ui.service"])
    with pytest.raises(SystemExit):
        tool.relocate(tmp_path, old, tmp_path / "ngs_ui", apply=True, force=False)
    assert (old / "cds_combined.bed").exists()


def test_check_reports_old_settings(tool, tmp_path, capsys, monkeypatch):
    monkeypatch.delenv("NGS_UI_BIOTOOLS_DIR", raising=False)
    monkeypatch.setenv("NGS_UI_HOST", "dgm")
    home = tmp_path / "NGS_UI"
    tree = tmp_path / "ref" / "ngs_ui"
    write(tree / "cds_combined.bed")
    write(home / "hosts" / "dgm.env", f"NGS_UI_HOST=dgm\nNGS_UI_REF_DIR={tmp_path / 'ref'}\n"
          "NGS_UI_GENEBE_DB=/home/n102968/NGS_UI/biotools/genebe/genebe_hg38.tsv.gz\n")
    write(home / "data" / "prs_config.json", json.dumps({"m": f"{tree}/prs/multi_v1"}))
    assert tool.check(home) == 1
    out = capsys.readouterr().out
    assert "OLD dgm.env: NGS_UI_GENEBE_DB=" in out and "ok  data/prs_config.json" in out
    assert f"biotools     {tree}  (exists)" in out
    write(home / "hosts" / "dgm.env", f"NGS_UI_HOST=dgm\nNGS_UI_REF_DIR={tmp_path / 'ref'}\n")
    assert tool.check(home) == 0


def test_sync_push_and_pull_copy_runtime_files_only(tool, tmp_path):
    old = old_tree(tmp_path)
    local = tmp_path / "dgm" / "ngs_ui"
    local.parent.mkdir()
    tool.relocate(tmp_path, old, local, apply=True, force=False)
    cache = local / "genebe" / "genebe_api_cache.sqlite"
    con = sqlite3.connect(cache)
    con.execute("CREATE TABLE t (x)")
    con.execute("INSERT INTO t VALUES (1)")
    con.commit()
    con.close()
    write(local / "genebe" / ".genebe_hg38.sqlite.123.tmp", "partial")
    write(local / "genebe" / "api_pending" / "a.tsv", "pending")
    master = tmp_path / "datalake" / "ngs_ui"
    write(master / "AnnotSV" / "x", "old copy")                     # adopted copy with leftovers
    write(master / "inhouse_af" / "phase0" / "y", "build")
    with pytest.raises(SystemExit):
        tool.sync(local, master, apply=True, force=False, init=False, pull=False)
    tool.sync(local, master, apply=False, force=False, init=True, pull=False)
    assert (master / "AnnotSV" / "x").exists()                      # preview changes nothing
    tool.sync(local, master, apply=True, force=False, init=True, pull=False)
    assert (master / "genebe" / "genebe_hg38.tsv.gz").stat().st_mtime == 1_700_000_000
    assert (master / "inhouse_af" / "inhouse_af.hg38.vcf.gz.tbi").exists()
    for gone in ("AnnotSV", "inhouse_af/phase0", "inhouse_af/per_sample", "genebe/api_pending",
                 "genebe/.genebe_hg38.sqlite.123.tmp", tool.RECORD):
        assert not (master / gone).exists(), gone
    copied = sqlite3.connect(master / "genebe" / "genebe_api_cache.sqlite")
    assert copied.execute("SELECT x FROM t").fetchall() == [(1,)]
    copied.close()
    assert (master / "genebe" / "genebe_api_cache.sqlite").stat().st_mtime_ns == cache.stat().st_mtime_ns

    dgx = tmp_path / "dgx" / "ngs_ui"
    tool.sync(master, dgx, apply=True, force=False, init=True, pull=True)
    assert (dgx / "cds_combined.bed").read_text() == "chr1\t1\t2\n"
    write(dgx / "genebe" / "genebe_hg38.sqlite.lock", "")            # in use on DGX: kept
    (local / "cds_combined.bed").unlink()
    tool.sync(local, master, apply=True, force=False, init=False, pull=False)
    tool.sync(master, dgx, apply=True, force=False, init=False, pull=True)
    assert not (dgx / "cds_combined.bed").exists()
    assert (dgx / "genebe" / "genebe_hg38.sqlite.lock").exists() and (dgx / tool.MARKER).exists()


def test_sync_only_between_ngs_ui_directories(tool, tmp_path):
    src = tmp_path / "ngs_ui"
    write(src / tool.MARKER, "")
    with pytest.raises(SystemExit):
        tool.sync(src, tmp_path / "home", apply=True, force=False, init=True, pull=True)


def _job(home, kind, name, host, status, age=0):
    path = home / "data" / "jobs" / kind / name / "state.json"
    write(path, json.dumps({"host": host, "status": status}))
    if age:
        t = path.stat().st_mtime - age
        os.utime(path, (t, t))
    return path


def test_push_if_idle_skips_while_another_host_runs_a_job(tool, tmp_path, monkeypatch, capsys):
    monkeypatch.delenv("NGS_UI_DATA_ROOT", raising=False)
    monkeypatch.setenv("NGS_UI_HOST", "dgm")
    home = tmp_path / "home"
    local = tmp_path / "dgm" / "ngs_ui"
    write(local / tool.MARKER, "")
    write(local / "cds_combined.bed", "v1")
    master = tmp_path / "datalake" / "ngs_ui"
    write(master / tool.MARKER, "")
    _job(home, "tertiary", "a", "dgm", "running")                 # this host: ignored
    _job(home, "somatic", "b", "dgx", "done")                     # finished: ignored
    _job(home, "prs", "c", "dgx", "running", age=13 * 3600)       # stale: ignored
    write(home / "data" / "jobs" / "rq1.json", json.dumps({"host": "dgx", "status": "failed"}))
    assert tool.other_host_jobs(home, "dgm") == []
    running = _job(home, "tertiary", "d", "dgx", "running")
    assert tool.other_host_jobs(home, "dgm") == ["dgx: tertiary/d/state.json (running)"]
    assert tool.sync(local, master, apply=True, force=False, init=False, pull=False,
                     if_idle_home=home) == 0
    assert "Skipped" in capsys.readouterr().out
    assert not (master / "cds_combined.bed").exists()
    running.write_text(json.dumps({"host": "dgx", "status": "done"}))
    tool.sync(local, master, apply=True, force=False, init=False, pull=False, if_idle_home=home)
    assert (master / "cds_combined.bed").read_text() == "v1"
    assert (master / tool.SYNC_LOCK).exists()
    tool.sync(local, master, apply=True, force=False, init=False, pull=False, if_idle_home=home)


def test_sync_refuses_overlap_and_skips_when_this_host_reads_the_master(tool, tmp_path, capsys):
    import fcntl
    local = tmp_path / "dgm" / "ngs_ui"
    write(local / tool.MARKER, "")
    master = tmp_path / "datalake" / "ngs_ui"
    write(master / tool.MARKER, "")
    assert tool.sync(master, master, apply=True, force=False, init=False, pull=False) == 0
    assert "nothing to sync" in capsys.readouterr().out
    with (master / tool.SYNC_LOCK).open("a") as held:
        fcntl.flock(held.fileno(), fcntl.LOCK_EX)
        with pytest.raises(SystemExit):
            tool.sync(local, master, apply=True, force=False, init=False, pull=False)
