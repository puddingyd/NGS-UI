import importlib.util
import sqlite3
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "backend"))

from app.services import storage  # noqa: E402

MOUNTINFO = """\
22 1 8:1 / / rw,relatime shared:1 - ext4 /dev/sda1 rw
40 22 0:50 / /home/datalake_Intermediate rw,relatime shared:30 - nfs4 hlake:/ifs/Genomics/Intermediate rw,vers=4.2
41 22 0:51 / /home/datalake_Raw rw,relatime shared:31 - nfs4 hlake:/ifs/Genomics/Raw/datalake_Raw rw,vers=4.2
42 22 8:2 / /scratch rw,relatime shared:32 - xfs /dev/nvme0n1 rw
43 22 8:2 /n102968/nf_work /home/n102968/NGS_UI/nf_work rw,relatime shared:32 - xfs /dev/nvme0n1 rw
44 22 0:60 / /mnt/with\\040space rw - nfs hlake:/x rw
"""


@pytest.fixture()
def mountinfo(tmp_path, monkeypatch):
    path = tmp_path / "mountinfo"
    path.write_text(MOUNTINFO)
    storage._fs_type_cached.cache_clear()
    monkeypatch.setattr(storage.os.path, "realpath", lambda p: str(p))
    monkeypatch.setattr(storage, "_existing", lambda p: Path(p))
    yield str(path)
    storage._fs_type_cached.cache_clear()


def test_read_mounts_unescapes_mount_points(mountinfo):
    points = dict(storage.read_mounts(mountinfo))
    assert points["/mnt/with space"] == "nfs"
    assert points["/home/datalake_Intermediate"] == "nfs4"


def test_filesystem_type_uses_longest_mount_prefix(mountinfo):
    assert storage.filesystem_type("/home/datalake_Intermediate/pipeline/NGS_UI/data", mountinfo) == "nfs4"
    assert storage.filesystem_type("/home/n102968/NGS_UI/nf_work/prs", mountinfo) == "xfs"
    assert storage.filesystem_type("/home/n102968/NGS_UI/data", mountinfo) == "ext4"
    # A path that merely starts with the same characters is not under the mount.
    assert storage.filesystem_type("/home/datalake_Intermediate2/x", mountinfo) == "ext4"


def test_journal_mode_auto_and_override(mountinfo, monkeypatch):
    monkeypatch.delenv("NGS_UI_SQLITE_JOURNAL_MODE", raising=False)
    nfs_db = "/home/datalake_Intermediate/pipeline/NGS_UI/data/manual_acmg.sqlite"
    local_db = "/home/n102968/NGS_UI/data/manual_acmg.sqlite"
    assert storage.sqlite_journal_mode(nfs_db, mountinfo) == "DELETE"
    assert storage.sqlite_journal_mode(local_db, mountinfo) == "WAL"
    monkeypatch.setenv("NGS_UI_SQLITE_JOURNAL_MODE", "wal")
    assert storage.sqlite_journal_mode(nfs_db, mountinfo) == "WAL"
    monkeypatch.setenv("NGS_UI_SQLITE_JOURNAL_MODE", "delete")
    assert storage.sqlite_journal_mode(local_db, mountinfo) == "DELETE"


def test_apply_switches_existing_wal_database_to_delete(tmp_path, monkeypatch):
    db = tmp_path / "x.sqlite"
    conn = sqlite3.connect(db)
    conn.execute("PRAGMA journal_mode=WAL")
    conn.execute("CREATE TABLE t (a)")
    conn.commit()
    conn.close()
    monkeypatch.setenv("NGS_UI_SQLITE_JOURNAL_MODE", "delete")
    conn = sqlite3.connect(db)
    assert storage.apply_sqlite_journal_mode(conn, db) == "DELETE"
    conn.execute("INSERT INTO t VALUES (1)")
    conn.commit()
    conn.close()
    assert not Path(str(db) + "-wal").exists()
    monkeypatch.setenv("NGS_UI_SQLITE_JOURNAL_MODE", "wal")
    conn = sqlite3.connect(db)
    assert storage.apply_sqlite_journal_mode(conn, db) == "WAL"
    conn.close()


def test_host_info_warns_when_work_roots_are_on_network(monkeypatch):
    from app import config
    from app.services import host_info
    monkeypatch.setattr(config, "HOST_ROLE_EXPLICIT", False)
    monkeypatch.setattr(host_info.storage, "is_network_fs",
                        lambda path, *a: str(path) == str(config.TERTIARY_NF_WORK_ROOT))
    warnings = host_info.warnings()
    assert any("NGS_UI_HOST" in w for w in warnings)
    assert any("NGS_UI_TERTIARY_NF_WORK_ROOT" in w for w in warnings)
    assert not any("NGS_UI_PRS_WORK_ROOT" in w for w in warnings)
    summary = host_info.summary()
    assert summary["host"] in ("dgm", "dgx")
    assert summary["tertiary_root"] == str(config.PIPELINE_OUT_ROOT)


def test_candidate_bed_follows_biotools_dir(monkeypatch):
    from app import config
    from app.services import snv_review
    monkeypatch.delenv("NGS_UI_CDS_CANDIDATE_BED", raising=False)
    assert snv_review._candidate_bed_path() == config.BIOTOOLS_DIR / "cds_combined.bed"
    monkeypatch.setenv("NGS_UI_CDS_CANDIDATE_BED", "/x/y.bed")
    assert snv_review._candidate_bed_path() == Path("/x/y.bed")


def test_service_template_renders_without_placeholders():
    spec = importlib.util.spec_from_file_location(
        "install_ngs_ui_service", ROOT / "scripts" / "install_ngs_ui_service.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    text = module.render({
        "HOST": "dgx", "USER": "n102968", "REPO": "/r/NGS-UI", "NGS_UI_HOME": "/r",
        "ENV_FILE": "/r/hosts/dgx.env", "PYTHON": "/r/venv/bin/python", "PORT": "8765",
    })
    assert "@" not in text
    assert "EnvironmentFile=/r/hosts/dgx.env" in text
    assert "KillMode=process" in text and "UMask=0002" in text
    env = module.env_file_text("dgm", "abc123")
    assert "NGS_UI_HOST=dgm" in env and "NGS_UI_EMR_CLIENT_ID=abc123" in env
    assert "NGS_UI_HOST=dgx" in module.env_file_text("dgx", "")
