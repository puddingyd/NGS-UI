"""scripts/migrate_ngs_ui_home.py with real rsync on a small fake NGS_UI_HOME."""
import importlib.util
import json
import os
import shutil
import sqlite3
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
pytestmark = pytest.mark.skipif(not shutil.which("rsync"), reason="rsync not installed")


@pytest.fixture()
def tool(monkeypatch):
    spec = importlib.util.spec_from_file_location("migrate_ngs_ui_home", ROOT / "scripts" / "migrate_ngs_ui_home.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    monkeypatch.setattr(module, "service_home", lambda: ("inactive", ""))
    monkeypatch.setattr(module, "active_units", lambda: [])
    monkeypatch.setattr(module, "running_jobs", lambda: [])
    return module


def write(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return path


@pytest.fixture()
def homes(tmp_path):
    src, dst = tmp_path / "local" / "NGS_UI", tmp_path / "datalake" / "NGS_UI"
    write(src / "NGS-UI" / "README.md", "repo")
    write(src / "NGS-UI" / ".venv" / "bin" / "python", "local venv")
    write(src / "NGS-UI" / "backend" / "__pycache__" / "x.pyc", "cache")
    write(src / "nf_work" / "work" / "big", "nextflow work")
    write(src / "prs_validation_work" / "study", "prs")
    write(src / "biotools" / "cds_combined.bed", "chr1\t1\t2\n")
    write(src / "biotools" / "dbnsfp" / "dbNSFP.gz", "large")
    write(src / "data" / "state.json", '{"a": 1}')
    write(src / "data" / "jobs" / "tertiary" / "j1" / "state.json", '{"status": "done"}')
    write(src / "hosts" / "dgm.env", f"NGS_UI_HOST=dgm\nNGS_UI_TERTIARY_NF_WORK_ROOT={src}/nf_work\n")
    write(src / "data" / "prs_config.json", json.dumps({"multi_model_dir": f"{src}/biotools/prs/multi_v1"}))
    write(src / "secrets.env", "GENEBE_USER=x\n")
    db = src / "data" / "manual_acmg.sqlite"
    conn = sqlite3.connect(db)
    conn.execute("PRAGMA journal_mode=WAL")
    conn.execute("CREATE TABLE t (a)")
    conn.execute("INSERT INTO t VALUES (1)")
    conn.commit()
    write(dst / "venv" / "bin" / "python", "shared venv")     # made in stage 0, target only
    yield src, dst, conn
    conn.close()


def run(tool, monkeypatch, src, dst, *mode):
    monkeypatch.setattr(sys, "argv", ["migrate", "--source", str(src), "--target", str(dst), *mode])
    return tool.main()


def test_copy_then_final_copies_everything_but_local_work(tool, homes, monkeypatch):
    src, dst, conn = homes
    assert run(tool, monkeypatch, src, dst, "--copy") == 0
    conn.close()                                              # the service stops
    write(dst / "data" / "left_over.txt", "only in target")
    # Same size and same mtime as the first copy: only a checksum pass sees it.
    state = src / "data" / "state.json"
    before = state.stat()
    state.write_text('{"a": 2}', encoding="utf-8")
    os.utime(state, ns=(before.st_atime_ns, before.st_mtime_ns))

    assert run(tool, monkeypatch, src, dst, "--final") == 0
    assert (dst / "NGS-UI" / "README.md").read_text() == "repo"
    assert (dst / "data" / "state.json").read_text() == '{"a": 2}'
    for gone in ("nf_work", "prs_validation_work", "biotools/dbnsfp", "NGS-UI/.venv",
                 "NGS-UI/backend/__pycache__", "data/left_over.txt"):
        assert not (dst / gone).exists(), gone
    assert (dst / "venv" / "bin" / "python").read_text() == "shared venv"
    assert not Path(str(src / "data" / "manual_acmg.sqlite") + "-wal").exists()
    copy = sqlite3.connect(f"file:{dst / 'data' / 'manual_acmg.sqlite'}?immutable=1", uri=True)
    try:
        assert copy.execute("SELECT a FROM t").fetchall() == [(1,)]
    finally:
        copy.close()
    assert (dst / "biotools" / "cds_combined.bed").stat().st_mtime_ns == \
        (src / "biotools" / "cds_combined.bed").stat().st_mtime_ns
    marker = json.loads((dst / tool.MARKER).read_text())
    assert [line.split(":")[0] for line in marker["old_path_references"]] == ["data/prs_config.json"]
    assert run(tool, monkeypatch, src, dst, "--verify") == 0
    with pytest.raises(SystemExit, match="already made"):
        run(tool, monkeypatch, src, dst, "--final")
    with pytest.raises(SystemExit, match="already made"):
        run(tool, monkeypatch, src, dst, "--copy")


def test_final_refuses_while_something_runs(tool, homes, monkeypatch):
    src, dst, conn = homes
    monkeypatch.setattr(tool, "running_jobs", lambda: ["123 nextflow run main_tertiary.nf"])
    assert run(tool, monkeypatch, src, dst, "--final") == 1
    assert not (dst / "NGS-UI").exists()


def test_final_refuses_with_an_active_job_record(tool, homes, monkeypatch):
    src, dst, conn = homes
    write(src / "data" / "jobs" / "prs" / "j2" / "state.json",
          json.dumps({"status": "running", "pid": os.getpid()}))
    assert run(tool, monkeypatch, src, dst, "--final") == 1


def test_exclusion_rules():
    spec = importlib.util.spec_from_file_location("m", ROOT / "scripts" / "migrate_ngs_ui_home.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    for rel in ("nf_work", "nf_work/x", "nf_work.hdd-backup-20261103/a", "NGS-UI/.venv/bin",
                "biotools/dbnsfp/x.gz", "biotools/hg38_gnomad41_genome.txt", "a/b/__pycache__/c.pyc"):
        assert module.excluded(rel), rel
    for rel in ("data/manual_acmg.sqlite", "biotools/genebe/genebe_hg38.tsv.gz", "nf_workers.txt",
                "NGS-UI/backend/app/main.py"):
        assert not module.excluded(rel), rel
    old = Path("/home/n102968/NGS_UI")
    assert not module._moved_reference("NGS_UI_TERTIARY_NF_WORK_ROOT=/home/n102968/NGS_UI/nf_work", old)
    assert module._moved_reference('"dir": "/home/n102968/NGS_UI/biotools/prs/multi_v1"', old)


def test_final_folds_a_left_over_wal_into_the_database(tool, homes, monkeypatch):
    src, dst, conn = homes
    db = src / "data" / "manual_acmg.sqlite"
    conn.execute("INSERT INTO t VALUES (2)")
    conn.commit()
    saved = {suffix: Path(str(db) + suffix).read_bytes() for suffix in ("", "-wal", "-shm")}
    conn.close()                                   # a crash would leave these behind
    for suffix, data in saved.items():
        Path(str(db) + suffix).write_bytes(data)
    assert run(tool, monkeypatch, src, dst, "--final") == 0
    assert not Path(str(db) + "-wal").exists() or Path(str(db) + "-wal").stat().st_size == 0
    assert not Path(str(dst / "data" / "manual_acmg.sqlite") + "-wal").exists()
    copy = sqlite3.connect(f"file:{dst / 'data' / 'manual_acmg.sqlite'}?immutable=1", uri=True)
    try:
        assert copy.execute("SELECT a FROM t ORDER BY a").fetchall() == [(1,), (2,)]
    finally:
        copy.close()


def test_check_only_writes_nothing(tool, homes, monkeypatch, capsys):
    src, dst, conn = homes
    before = sorted(p.relative_to(dst) for p in dst.rglob("*"))
    assert run(tool, monkeypatch, src, dst) == 0
    out = capsys.readouterr().out
    assert sorted(p.relative_to(dst) for p in dst.rglob("*")) == before
    assert "CHECK ONLY" in out and "data/prs_config.json" in out
    assert "hosts/dgm.env" not in out.split("still name the old location")[1].split("==")[0]


def test_records_and_excluded_symlinks_are_not_reported_as_work(tool, homes, monkeypatch, capsys):
    src, dst, conn = homes
    write(src / "biotools" / "genebe" / "api_pending" / "a.json", f'{{"path": "{src}/biotools/genebe/x.tsv.gz"}}')
    write(src / "nf_work.hdd-backup-1" / "x", "old work")
    (src / "nf_work.hdd-backup-1" / "link").symlink_to(src / "nf_work.hdd-backup-1" / "x")
    (src / "data" / "link").symlink_to(src / "data" / "state.json")
    write(src / ".nf_work.ngs-ui-locks" / "admission.lock", "")
    assert run(tool, monkeypatch, src, dst) == 0
    out = capsys.readouterr().out
    settings = out.split("still name the old location")[1].split("== symlinks")[0]
    assert "data/prs_config.json" in settings and "records only" in settings
    assert "biotools/genebe/api_pending/ (1)" in settings
    assert "symlinks pointing into the old location: 1" in out
    assert f"{src}/data/link" in out and "hdd-backup-1/link" not in out
    assert "skip  .nf_work.ngs-ui-locks/" in out


def test_copy_is_rate_limited_by_default(tool, homes, monkeypatch):
    src, dst, conn = homes
    calls = []
    real = tool.run
    monkeypatch.setattr(tool, "run", lambda cmd, **kw: calls.append(cmd) or real(cmd, **kw))
    assert run(tool, monkeypatch, src, dst, "--copy") == 0
    assert f"--bwlimit={tool.COPY_BWLIMIT_MB * 1024}" in calls[-1]
    assert run(tool, monkeypatch, src, dst, "--copy", "--bwlimit", "0") == 0
    assert not any(a.startswith("--bwlimit") for a in calls[-1])
    assert tool.rsync_args(src, dst, bwlimit_mb=20)[2] == "--bwlimit=20480"


def test_non_sqlite_db_files_and_references_to_uncopied_paths_are_not_problems(tool, homes, monkeypatch, capsys):
    src, dst, conn = homes
    write(src / "biotools" / "exomiser" / "2508_hg38_clinvar.mv.db", "H2 database, not SQLite")
    write(src / "hosts" / "dgm.env",
          f"NGS_UI_HOST=dgm\nNGS_UI_VENV_PYTHON={src}/NGS-UI/.venv/bin/python\n")
    conn.close()
    assert run(tool, monkeypatch, src, dst, "--final") == 0
    out = capsys.readouterr().out
    assert "PROBLEMS" not in out and "not a database" not in out
    refs = out.split("still name the old location")[1]
    assert "data/prs_config.json" in refs and "hosts/dgm.env" not in refs
    assert (dst / tool.MARKER).exists()
