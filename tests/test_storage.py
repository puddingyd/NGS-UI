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
        "BIOTOOLS_DIR": "/home/pipeline/reference/hg38/ngs_ui",
    })
    assert "@" not in text
    assert "EnvironmentFile=/r/hosts/dgx.env" in text
    assert "KillMode=process" in text and "UMask=0002" in text
    assert "RequiresMountsFor=/r /home/pipeline/reference/hg38/ngs_ui" in text
    env = module.env_file_text("dgm", "abc123")
    assert "NGS_UI_HOST=dgm" in env and "NGS_UI_EMR_CLIENT_ID=abc123" in env
    assert "NGS_UI_HOST=dgx" in module.env_file_text("dgx", "")


# ── moving NGS_UI_HOME must not rebuild cases (signatures ignore file paths) ──
RAW_TSV = (
    "CHROM\tPOS\tREF\tALT\tGENE\tTRANSCRIPT\tHGVS_C\tHGVS_P\tCONSEQUENCE\tIMPACT\tDP_DV\n"
    "chr1\t1000\tA\tG\tAAA\tNM_1\tc.1\tp.1\tmis\tMODERATE\t30\n"
)


def test_without_paths_drops_only_path_keys():
    value = {"path": "/a", "size": 1, "nested": {"path": "/b", "mtime_ns": 2}, "items": [{"path": "/c", "x": 3}]}
    assert storage.without_paths(value) == {"size": 1, "nested": {"mtime_ns": 2}, "items": [{"x": 3}]}


def test_review_tsv_kept_when_reference_files_move_with_same_size_and_mtime(tmp_path, monkeypatch):
    import json
    import shutil
    from app.services import snv_review
    old, new = tmp_path / "old_home", tmp_path / "new_home"
    old.mkdir()
    (old / "cds.bed").write_text("chr1\t900\t2000\n", encoding="utf-8")
    (old / "msa.tsv.bgz").write_bytes(b"x" * 10)
    (old / "msa.tsv.bgz.tbi").write_bytes(b"y" * 5)
    raw = tmp_path / "raw.tsv"
    raw.write_text(RAW_TSV, encoding="utf-8")
    post = tmp_path / "post"

    def ensure(home):
        monkeypatch.setenv("NGS_UI_CDS_CANDIDATE_BED", str(home / "cds.bed"))
        return snv_review.ensure_review_tsv(raw, output_dir=post, test_type="WES",
                                            gpn_msa_db=home / "msa.tsv.bgz", research_only=False)

    review = ensure(old)
    before = review.stat()
    shutil.copytree(old, new)          # copy2 keeps size and mtime_ns, like rsync -a
    ensure(new)
    after = review.stat()
    assert (after.st_ino, after.st_mtime_ns) == (before.st_ino, before.st_mtime_ns)
    manifest = json.loads(review.with_suffix(review.suffix + ".source.json").read_text())
    assert manifest["candidate_bed"]["path"] == str(new / "cds.bed")
    assert manifest["gpn_msa"]["database"]["path"] == str(new / "msa.tsv.bgz")

    (new / "cds.bed").write_text("chr1\t900\t3000\n", encoding="utf-8")   # real change
    ensure(new)
    assert review.stat().st_ino != before.st_ino


def test_acmg_engine_results_stay_current_when_reference_tables_move(tmp_path, monkeypatch):
    from app.services.acmg_engine import runner
    review = tmp_path / "review.tsv"
    review.write_text("x", encoding="utf-8")

    class Refs:
        def __init__(self, path, size):
            self.version = {"refs_db": {"path": path, "size": size, "mtime": 1},
                            "clinvar_cases": {"path": path + ".cases", "size": 9, "mtime": 2},
                            "schema_version": "2"}

    stored = {"core": runner.core_signature(review, Refs("/old/acmg_refs.sqlite", 5)), "omim": "ok"}
    monkeypatch.setattr(runner, "read_manifest", lambda path: stored)
    assert runner.is_current(tmp_path / "x.sqlite", review, Refs("/new/acmg_refs.sqlite", 5))
    assert not runner.is_current(tmp_path / "x.sqlite", review, Refs("/new/acmg_refs.sqlite", 6))


def test_genebe_sqlite_cache_kept_for_a_copy_of_the_same_database(tmp_path):
    import shutil
    import sqlite3
    spec = importlib.util.spec_from_file_location(
        "annotate_acmg_genebe", ROOT / "scripts" / "annotate_acmg_genebe.py")
    genebe = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(genebe)
    old = tmp_path / "old" / "genebe_hg38.tsv.gz"
    old.parent.mkdir()
    old.write_bytes(b"data")
    cache = tmp_path / "genebe.sqlite"
    with sqlite3.connect(cache) as conn:
        conn.execute("CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT)")
        conn.executemany("INSERT INTO meta VALUES (?, ?)", genebe._db_signature(old).items())
    new = tmp_path / "new" / "genebe_hg38.tsv.gz"
    new.parent.mkdir()
    shutil.copy2(old, new)             # new path and ctime, same size and mtime
    assert genebe._sqlite_is_current(cache, new)
    new.write_bytes(b"other")
    assert not genebe._sqlite_is_current(cache, new)


def test_every_unit_template_renders_and_timers_point_at_their_service(monkeypatch):
    spec = importlib.util.spec_from_file_location(
        "install_ngs_ui_service", ROOT / "scripts" / "install_ngs_ui_service.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    values = {"HOST": "dgx", "USER": "n102968", "REPO": "/r/NGS-UI", "NGS_UI_HOME": "/r",
              "ENV_FILE": "/r/hosts/dgx.env", "PYTHON": "/r/venv/bin/python", "PORT": "8765",
              "BIOTOOLS_DIR": "/ref/ngs_ui"}
    for task in module.TASKS:
        service = module.render(values, module.UNIT_DIR / f"{task}.service.in")
        assert "@" not in service and "/home/n102968" not in service
        assert "EnvironmentFile=/r/hosts/dgx.env" in service
        assert "ExecStart=/r/venv/bin/python " in service and "UMask=0002" in service
        timer = (module.UNIT_DIR / f"{task}.timer").read_text()
        assert f"Unit={task}.service" in timer
    assert module.task_name("litvar2-update") == "ngs-ui-litvar2-update"
    assert module.task_name("ngs-ui-clinvar-update.timer") == "ngs-ui-clinvar-update"
    monkeypatch.setattr(module, "systemctl_show",
                        lambda prop, unit=module.WEB_UNIT: "/x/NGS_UI/hosts/dgm.env (ignore_errors=no)")
    assert module.installed_host() == "dgm"


def test_worker_template_and_python_from_host_file(tmp_path):
    spec = importlib.util.spec_from_file_location(
        "install_ngs_ui_service", ROOT / "scripts" / "install_ngs_ui_service.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    worker = module.render({"HOST": "dgm", "USER": "u", "REPO": "/r/NGS-UI", "NGS_UI_HOME": "/r",
                            "ENV_FILE": "/r/hosts/dgm.env", "PYTHON": "/v/bin/python", "PORT": "8765",
                            "VENV_BIN": "/v/bin", "BIOTOOLS_DIR": "/ref/ngs_ui"}, module.UNIT_DIR / "ngs-ui-worker.service.in")
    assert "ExecStart=/v/bin/rq worker --url redis://127.0.0.1:6379/0 ngs-ui" in worker
    assert "EnvironmentFile=/r/hosts/dgm.env" in worker and "@" not in worker
    env = tmp_path / "dgm.env"
    env.write_text("NGS_UI_HOST=dgm\nNGS_UI_VENV_PYTHON=/local/.venv/bin/python\n")
    assert module.default_python(tmp_path, env) == Path("/local/.venv/bin/python")
    for host in ("dgm", "dgx"):
        assert module.env_file_value(ROOT / "deploy" / "hosts" / f"{host}.env.example", "NGS_UI_VENV_PYTHON")


def test_user_unit_drops_system_only_lines():
    spec = importlib.util.spec_from_file_location(
        "install_ngs_ui_service", ROOT / "scripts" / "install_ngs_ui_service.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    values = {"HOST": "b200", "USER": "u", "REPO": "/r/NGS-UI", "NGS_UI_HOME": "/r",
              "ENV_FILE": "/r/hosts/b200.env", "PYTHON": "/v/bin/python", "PORT": "8766",
              "VENV_BIN": "/v/bin", "BIOTOOLS_DIR": "/ref/ngs_ui"}
    module.USER_SCOPE = True
    try:
        web = module.render(values)
        assert module.systemctl("show", "x")[:2] == ["systemctl", "--user"]
        assert module.unit_dir() == module.USER_DIR
    finally:
        module.USER_SCOPE = False
    assert "User=" not in web and "RequiresMountsFor=" not in web
    assert "WantedBy=default.target" in web and "multi-user" not in web
    assert "--port 8766" in web and "KillMode=process" in web and "UMask=0002" in web
    assert "User=u" in module.render(values)


def test_apply_journal_mode_keeps_working_when_another_reader_blocks_the_switch(tmp_path, monkeypatch):
    db = tmp_path / "busy.sqlite"
    first = sqlite3.connect(db)
    first.execute("PRAGMA journal_mode=WAL")
    first.execute("CREATE TABLE t (a)")
    first.commit()
    reader = sqlite3.connect(db)
    reader.execute("SELECT * FROM t").fetchall()
    monkeypatch.setattr(storage, "sqlite_journal_mode", lambda path: "DELETE")
    writer = sqlite3.connect(db, timeout=0.1)
    assert storage.apply_sqlite_journal_mode(writer, db) == "WAL"   # no exception
    writer.execute("INSERT INTO t VALUES (1)")
    writer.commit()
    for c in (writer, reader, first):
        c.close()


def test_sqlite_journal_modes_lists_and_converts(tmp_path, monkeypatch, capsys):
    import importlib.util
    spec = importlib.util.spec_from_file_location("sjm", ROOT / "scripts" / "sqlite_journal_modes.py")
    tool = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(tool)
    home = tmp_path / "home"
    (home / "data").mkdir(parents=True)
    (home / "nf_work").mkdir()
    wal = home / "data" / "rec.sqlite"
    conn = sqlite3.connect(wal)
    conn.execute("PRAGMA journal_mode=WAL")
    conn.execute("CREATE TABLE t (a)")
    conn.commit()
    conn.close()
    sqlite3.connect(home / "data" / "plain.sqlite").execute("CREATE TABLE t (a)").connection.close()
    (home / "data" / "h2.mv.db").write_bytes(b"H2 not sqlite")
    skipped = home / "nf_work" / "x.sqlite"
    c2 = sqlite3.connect(skipped)
    c2.execute("PRAGMA journal_mode=WAL")
    c2.execute("CREATE TABLE t (a)")
    c2.close()
    monkeypatch.setattr(tool.storage, "is_network_fs", lambda path: True)
    monkeypatch.setattr(tool, "services_running", lambda: [])
    assert tool.main(["--home", str(home)]) == 0
    out = capsys.readouterr().out
    assert "2 SQLite databases" in out and "WAL  data/rec.sqlite" in out and "nf_work" not in out
    assert tool.header_mode(wal) == "WAL"
    assert tool.main(["--home", str(home), "--convert"]) == 0
    assert tool.header_mode(wal) == "DELETE"
    monkeypatch.setattr(tool, "services_running", lambda: ["ngs-ui"])
    assert tool.main(["--home", str(home), "--convert"]) == 1


def test_redis_template_and_new_host_env_file():
    spec = importlib.util.spec_from_file_location(
        "install_ngs_ui_service", ROOT / "scripts" / "install_ngs_ui_service.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    example = ROOT / "deploy" / "hosts" / "dgx.env.example"
    sif = module.env_file_value(example, "NGS_UI_REDIS_SIF")
    data = module.env_file_value(example, "NGS_UI_REDIS_DIR")
    assert sif.endswith(".sif") and data.startswith("/raid/")
    unit = module.render({"HOST": "dgx", "USER": "u", "ENV_FILE": "/r/hosts/dgx.env",
                          "REDIS_SIF": sif, "REDIS_DIR": data, "APPTAINER": "/usr/bin/apptainer"},
                         module.UNIT_DIR / "ngs-ui-redis.service.in")
    assert "@" not in unit
    assert f"--bind {data}:/data {sif} redis-server --bind 127.0.0.1" in unit
    assert "Before=ngs-ui.service ngs-ui-worker.service" in unit
    assert module.env_file_value(example, "PATH").startswith("/home/n102968/bin:")
    text = module.env_file_text("b200", "")
    assert "NGS_UI_HOST=b200" in text and text.startswith("# NGS-UI host settings for b200.")
