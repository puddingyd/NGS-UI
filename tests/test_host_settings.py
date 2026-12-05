"""Per-host locations: settings page store, live path lookups, placeholders,
PRS model lock checked by content, and the import tools."""
import hashlib
import importlib.util
import json
import sys
import types
from pathlib import Path

import pytest

from app import config, default_paths
from app.services import host_settings, prs_paths

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def settings(tmp_path, monkeypatch):
    for name in ("NGS_UI_REF_DIR", "NGS_UI_BIOTOOLS_DIR", "NGS_UI_TERTIARY_NF_WORK_ROOT",
                 "NGS_UI_PRS_WORK_ROOT", "NGS_UI_HOST"):
        monkeypatch.delenv(name, raising=False)
    # A value left as a plain attribute by another test's monkeypatch would
    # hide the live lookup.
    for name in config._LAZY:
        if name in vars(config):
            monkeypatch.delattr(config, name)
    path = tmp_path / "host_settings.json"
    monkeypatch.setenv("NGS_UI_HOST_SETTINGS", str(path))
    default_paths.clear_cache()
    yield path
    default_paths.clear_cache()


def write_settings(path, hosts, revision=1):
    path.write_text(json.dumps({"schema": 1, "revision": revision, "hosts": hosts, "history": []}))
    default_paths.clear_cache()


# ---------------------------------------------------------------- default_paths
def test_settings_then_env_then_default(settings, tmp_path, monkeypatch):
    assert default_paths.ref_dir() == Path(default_paths.DEFAULT_REF_DIR)
    write_settings(settings, {"dgm": {"ref_dir": str(tmp_path / "ref"), "nf_work_root": str(tmp_path / "w")}})
    assert default_paths.ref_dir() == tmp_path / "ref"
    assert default_paths.biotools_dir() == tmp_path / "ref" / "ngs_ui"
    assert default_paths.prs_dir() == tmp_path / "ref" / "ngs_ui" / "prs" / "intervene"
    assert default_paths.nf_work_root() == tmp_path / "w"
    monkeypatch.setenv("NGS_UI_REF_DIR", "/env/ref")
    assert default_paths.ref_dir() == Path("/env/ref")
    assert default_paths.ref_dir("dgm") == tmp_path / "ref"       # a named host: its settings


def test_host_found_by_machine_name(settings, monkeypatch):
    monkeypatch.setattr(default_paths, "machine_name", lambda: "node-b200")
    write_settings(settings, {"dgm": {"machine": "dgm1"}, "b200": {"machine": "node-b200"}})
    assert default_paths.host_name() == "b200"
    monkeypatch.setenv("NGS_UI_HOST", "dgx")
    assert default_paths.host_name() == "dgx"


def test_config_attributes_follow_settings_without_restart(settings, tmp_path):
    write_settings(settings, {"dgm": {"ref_dir": str(tmp_path / "a"), "nf_work_root": str(tmp_path / "w1")}})
    assert config.BIOTOOLS_DIR == tmp_path / "a" / "ngs_ui"
    assert config.PRS_WORK_ROOT == tmp_path / "w1" / "prs"
    write_settings(settings, {"dgm": {"ref_dir": str(tmp_path / "b"), "nf_work_root": str(tmp_path / "w2")}}, 2)
    assert config.BIOTOOLS_DIR == tmp_path / "b" / "ngs_ui"
    assert config.GENEBE_DB == tmp_path / "b" / "ngs_ui" / "genebe" / "genebe_hg38.tsv.gz"
    assert config.TERTIARY_NF_WORK_ROOT == tmp_path / "w2"


def test_job_env_snapshots_locations(settings, tmp_path):
    write_settings(settings, {"dgm": {"ref_dir": str(tmp_path / "ref"), "nf_work_root": str(tmp_path / "w")}})
    env = default_paths.job_env({"PATH": "/bin"})
    assert env["NGS_UI_REF_DIR"] == str(tmp_path / "ref")
    assert env["NGS_UI_BIOTOOLS_DIR"] == str(tmp_path / "ref" / "ngs_ui")
    assert env["NGS_UI_TERTIARY_NF_WORK_ROOT"] == str(tmp_path / "w")
    assert env["PATH"] == "/bin"


def test_placeholders_and_tokens(settings, tmp_path, monkeypatch):
    (tmp_path / "ref" / "ngs_ui").mkdir(parents=True)
    write_settings(settings, {"dgm": {"ref_dir": str(tmp_path / "ref"), "nf_work_root": str(tmp_path / "none")}})
    monkeypatch.setattr(default_paths, "DATALAKE_MOUNTS", ())
    out = default_paths.expand({"a": ["${prs_dir}/x", "${containers_dir}/v.sif"], "b": "/home:/home,${binds}", "n": 3})
    assert out["a"] == [f"{tmp_path}/ref/ngs_ui/prs/intervene/x", f"{tmp_path}/ref/ngs_ui/containers/v.sif"]
    assert out["b"] == f"/home:/home,{tmp_path}/ref" and out["n"] == 3
    monkeypatch.setattr(default_paths, "container_binds", lambda: [])
    assert default_paths.expand("/home:/home,${binds}") == "/home:/home"
    assert default_paths.expand_tokens("x='@NGS_UI_PRS_DIR@/c'") == f"x='{tmp_path}/ref/ngs_ui/prs/intervene/c'"


def test_container_prefers_platform_reference(settings, tmp_path, monkeypatch):
    write_settings(settings, {"dgm": {"ref_dir": str(tmp_path / "ref"), "nf_work_root": str(tmp_path / "w")}})
    old = tmp_path / "old"
    old.mkdir()
    (old / "vep_115.sif").write_text("old")
    monkeypatch.setattr(default_paths, "CONTAINER_FALLBACK_DIRS", (str(old),))
    assert default_paths.container("vep_115.sif") == old / "vep_115.sif"
    new = tmp_path / "ref" / "ngs_ui" / "containers" / "vep_115.sif"
    new.parent.mkdir(parents=True)
    new.write_text("new")
    assert default_paths.container("vep_115.sif") == new


# ---------------------------------------------------------------- host_settings
def host(name, ref, work, machine=""):
    return {"name": name, "ref_dir": ref, "nf_work_root": work, "machine": machine}


def test_save_records_history_and_checks_revision(settings, monkeypatch):
    monkeypatch.setattr(host_settings, "running_jobs", lambda: [])
    view = host_settings.view()
    assert view["current"] == "dgm" and view["revision"] == 0
    view = host_settings.save([host("dgm", "/r", "/w"), host("dgx", "/m", "/raid/w", "dgx2")],
                              user="tester", revision=0)
    assert view["revision"] == 1
    assert {h["name"]: h["ref_dir"] for h in view["hosts"]} == {"dgm": "/r", "dgx": "/m"}
    assert default_paths.ref_dir() == Path("/r")                  # applies at once
    assert any(h["host"] == "dgx" and h["field"] == "machine" and h["new"] == "dgx2" for h in view["history"])
    with pytest.raises(host_settings.Conflict):
        host_settings.save([host("dgm", "/r2", "/w")], user="other", revision=0)
    view = host_settings.save([host("dgm", "/r", "/w")], user="tester", revision=1)   # dgx removed
    assert [h["name"] for h in view["hosts"]] == ["dgm"]
    assert view["history"][0]["field"] == "remove"


@pytest.mark.parametrize("hosts, message", [
    ([host("dgx", "/a", "/b")], "不可移除"),
    ([host("dgm", "relative", "/b")], "絕對路徑"),
    ([host("dgm", "/a", "/b"), host("Bad Name", "/a", "/b")], "主機名稱"),
    ([host("dgm", "/a", "/b"), host("dgm", "/a", "/b")], "重複"),
    ([host("dgm", "/a", "/b", "bad host!")], "機器名稱"),
])
def test_save_rejects_bad_input(settings, monkeypatch, hosts, message):
    monkeypatch.setattr(host_settings, "running_jobs", lambda: [])
    with pytest.raises(host_settings.SettingsError, match=message):
        host_settings.save(hosts, user="t", revision=0)


def test_save_refuses_this_hosts_change_while_jobs_run(settings, monkeypatch):
    monkeypatch.setattr(host_settings, "running_jobs", lambda: ["pid 1: nextflow run"])
    write_settings(settings, {"dgm": {"ref_dir": "/r", "nf_work_root": "/w"}}, revision=0)
    with pytest.raises(host_settings.SettingsError, match="正在執行"):
        host_settings.save([host("dgm", "/r2", "/w")], user="t", revision=0)
    # Another host's paths can change meanwhile.
    view = host_settings.save([host("dgm", "/r", "/w"), host("dgx", "/m", "/x")], user="t", revision=0)
    assert view["revision"] == 1


def test_check_reports_items_on_this_host_only(settings, tmp_path, monkeypatch):
    ref = tmp_path / "ref"
    (ref / "tertiary").mkdir(parents=True)
    (ref / "Homo_sapiens_assembly38.fasta.fai").write_text("")
    lock = ref / "ngs_ui" / "prs" / "intervene" / "pipeline" / "PGS004879_integrated_v2" / "method2_model_lock.json"
    lock.parent.mkdir(parents=True)
    lock.write_text("other")
    result = host_settings.check("dgm", str(ref), str(tmp_path / "work"))
    assert result["verified"]
    status = {i["label"]: i for i in result["items"]}
    assert status["平台 reference"]["status"] == "ok"
    assert status["Nextflow 工作目錄可寫入"]["status"] == "ok"
    locks = [i for i in result["items"] if i["path"] == str(lock)]
    assert locks and locks[0]["status"] == "warn" and "SHA256" in locks[0]["note"]
    assert host_settings.check("dgx", "/m", "/w")["verified"] is False


# ---------------------------------------------------------------- PRS model lock
def load_model_lock():
    spec = importlib.util.spec_from_file_location("model_lock_test", ROOT / "research/prs/model_lock.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class Died(Exception):
    pass


def fake_m2(expected):
    m2 = types.SimpleNamespace()
    m2.SCHEMA = "LOCK_V1"
    m2.MODEL_FILES = ("PGS004879_modelA_v0.score.tsv", "PGS004879_modelB_v0.score.tsv")
    m2.EXPECTED = expected
    m2.sha256 = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
    m2.gzip_content_sha256 = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()

    def die(message):
        raise Died(message)
    m2.die = die
    return m2


def frozen_tree(root, frozen_root):
    """A research-project layout whose lock records *frozen_root* paths."""
    model = root / "sensitivity" / "canonical_v0"
    model.mkdir(parents=True)
    (model / "PGS004879_modelA_v0.score.tsv").write_text("A")
    (model / "PGS004879_modelB_v0.score.tsv").write_text("B")
    source = root / "resources" / "scorefiles" / "PGS004879.txt.gz"
    source.parent.mkdir(parents=True)
    source.write_text("S")
    lock = root / "pipeline" / "PGS004879_integrated_v2" / "method2_model_lock.json"
    lock.parent.mkdir(parents=True)
    sha = lambda text: hashlib.sha256(text.encode()).hexdigest()
    lock.write_text(json.dumps({
        "schema": "LOCK_V1",
        "model_dir": str(frozen_root / "sensitivity" / "canonical_v0"),
        "source_path": str(frozen_root / "resources" / "scorefiles" / "PGS004879.txt.gz"),
        "sha256": {"PGS004879_modelA_v0.score.tsv": sha("A"), "PGS004879_modelB_v0.score.tsv": sha("B")},
    }))
    expected = {"original_source_decompressed_sha256": sha("S"), "score_a_sha256": sha("A"),
                "score_b_sha256": sha("B")}
    return model, lock, source, expected


def test_model_lock_accepts_moved_tree_and_keeps_content_checks(tmp_path):
    ml = load_model_lock()
    moved = tmp_path / "ref" / "ngs_ui" / "prs" / "intervene"
    model, lock, source, expected = frozen_tree(moved, Path("/home/someone/2026_INTERVENE_PRS"))
    m2 = fake_m2(expected)
    validate = ml.make_validator(m2, hashlib.sha256(lock.read_bytes()).hexdigest())
    assert validate(model, lock, source)["schema"] == "LOCK_V1"
    with pytest.raises(Died, match="differs from the frozen"):
        ml.make_validator(m2, "0" * 64)(model, lock, source)
    other = tmp_path / "elsewhere"
    other.mkdir()
    with pytest.raises(Died, match="Model directory differs"):
        validate(other, lock, source)
    (model / "PGS004879_modelA_v0.score.tsv").write_text("changed")
    with pytest.raises(Died, match="LOCK VIOLATION"):
        validate(model, lock, source)


def test_model_lock_original_location_still_matches(tmp_path):
    ml = load_model_lock()
    root = tmp_path / "2026_INTERVENE_PRS"
    model, lock, source, expected = frozen_tree(root, root)
    validate = ml.make_validator(fake_m2(expected), hashlib.sha256(lock.read_bytes()).hexdigest())
    assert validate(model, lock, source)


def test_model_lock_patch_is_installed_for_frozen_module(tmp_path, monkeypatch):
    ml = load_model_lock()
    fake = tmp_path / "scoring_v211"
    fake.mkdir()
    (fake / "method2_score.py").write_text("def validate_locked_model(*a):\n    return 'frozen'\n")
    monkeypatch.syspath_prepend(str(fake))
    monkeypatch.delitem(sys.modules, "method2_score", raising=False)
    saved = list(sys.meta_path)
    try:
        ml.install()
        import method2_score  # noqa: F401
        assert getattr(method2_score.validate_locked_model, ml.MARK, False)
    finally:
        sys.meta_path[:] = saved
        sys.modules.pop("method2_score", None)


def test_platform_site_is_on_prs_job_pythonpath():
    assert (prs_paths.PLATFORM_SITE / "sitecustomize.py").is_file()


# ---------------------------------------------------------------- PRS Nextflow configs
def test_rendered_source_resolves_tokens_and_relative_includes(settings, tmp_path):
    write_settings(settings, {"dgm": {"ref_dir": str(tmp_path / "ref"), "nf_work_root": str(tmp_path / "w")}})
    conf = tmp_path / "ref" / "ngs_ui" / "prs" / "intervene" / "resources" / "config"
    conf.mkdir(parents=True)
    (conf / "base.config").write_text("process.container = '@NGS_UI_PRS_DIR@/resources/containers/p.img'\n")
    (conf / "raw.config").write_text("includeConfig 'base.config'\nparams.ref = \"@NGS_UI_REF_DIR@/x.fa\"\n")
    (conf / "plain.config").write_text("includeConfig 'other.config'\n")
    path, files = prs_paths.rendered_source("k", {"k": str(conf / "raw.config")}, tmp_path / "rt")
    text = files[path]
    assert f'params.ref = "{tmp_path}/ref/x.fa"' in text
    base = next(p for p in files if p != path)
    assert f"includeConfig '{base}'" in text
    assert f"{tmp_path}/ref/ngs_ui/prs/intervene/resources/containers/p.img" in files[base]
    assert prs_paths.rendered_source("k", {"k": str(conf / "plain.config")}, tmp_path / "rt") is None


# ---------------------------------------------------------------- import tools
@pytest.fixture
def tool(monkeypatch):
    spec = importlib.util.spec_from_file_location("ngs_ui_reference_imp", ROOT / "scripts" / "ngs_ui_reference.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    monkeypatch.setattr(module, "running_jobs", lambda: [])
    monkeypatch.setattr(module, "active_services", lambda: [])
    return module


def research_project(base):
    project = base / "2026_INTERVENE_PRS"
    for rel in ("pipeline/PGS004879_integrated_v2/vendor", "sensitivity/canonical_v0", "resources/config",
                "resources/containers", "resources/dbsnp157", "resources/reference_panels",
                "resources/scorefiles", "26T00970"):
        (project / rel).mkdir(parents=True)
    (project / "pipeline/PGS004879_integrated_v2/method2_model_lock.json").write_text("lock")
    (project / "pipeline/PGS004879_integrated_v2/vendor/raw.sh").write_text("raw")
    (project / "resources/config/raw.config").write_text(
        f"singularity.cacheDir = '{project}/resources/containers'\nincludeConfig 'base.config'\n")
    return project


def test_import_prs_moves_and_writes_placeholders(tool, settings, tmp_path, monkeypatch):
    monkeypatch.setattr(tool, "PRS_LOCK_SHA256", hashlib.sha256(b"lock").hexdigest())
    ref = tmp_path / "ref"
    (ref / "ngs_ui").mkdir(parents=True)
    monkeypatch.setenv("NGS_UI_BIOTOOLS_DIR", str(ref / "ngs_ui"))
    project = research_project(tmp_path)
    home = tmp_path / "home"
    (home / "data").mkdir(parents=True)
    cfg = {"project": str(project), "raw_work": f"{project}/26T00970",
           "raw_script": f"{project}/pipeline/PGS004879_integrated_v2/vendor/raw.sh",
           "method2_model_dir": f"{project}/sensitivity/canonical_v0",
           "raw_nextflow_config": f"{project}/resources/config/raw.config",
           "fasta": f"{ref}/Homo_sapiens_assembly38.fasta",
           "multi_model_dir": f"{ref}/ngs_ui/prs/multi_v1", "min_dp": 10}
    (home / "data/prs_config.json").write_text(json.dumps(cfg))
    assert tool.import_prs(home, project, apply=False, force=False) == 0
    assert (project / "sensitivity").exists()                       # preview: nothing moved
    assert tool.import_prs(home, project, apply=True, force=False) == 0
    target = ref / "ngs_ui/prs/intervene"
    assert (target / "sensitivity/canonical_v0").is_dir() and not (project / "sensitivity/canonical_v0").exists()
    new = json.loads((home / "data/prs_config.json").read_text())
    assert new["project"] == new["raw_work"] == "${prs_dir}"
    assert new["raw_script"] == "${prs_dir}/pipeline/PGS004879_integrated_v2/vendor/raw.sh"
    assert new["fasta"] == "${ref_dir}/Homo_sapiens_assembly38.fasta"
    assert new["multi_model_dir"] == "${biotools_dir}/prs/multi_v1" and new["min_dp"] == 10
    text = (target / "resources/config/raw.config").read_text()
    assert "@NGS_UI_PRS_DIR@/resources/containers" in text and str(project) not in text
    assert (target / "resources/config/raw.config.before-ngs-ui").is_file()
    assert list((home / "data").glob("prs_config.json.bak-import-prs-*"))
    assert tool.import_prs(home, project, apply=True, force=False) == 0   # again: nothing to do


def test_import_prs_refuses_unmoved_files_before_moving(tool, settings, tmp_path, monkeypatch):
    monkeypatch.setattr(tool, "PRS_LOCK_SHA256", hashlib.sha256(b"lock").hexdigest())
    (tmp_path / "ref/ngs_ui").mkdir(parents=True)
    monkeypatch.setenv("NGS_UI_BIOTOOLS_DIR", str(tmp_path / "ref/ngs_ui"))
    project = research_project(tmp_path)
    home = tmp_path / "home"
    (home / "data").mkdir(parents=True)
    (home / "data/prs_config.json").write_text(json.dumps({"dbsnp": f"{project}/other/db.gz"}))
    with pytest.raises(SystemExit):
        tool.import_prs(home, project, apply=True, force=False)
    assert (project / "sensitivity/canonical_v0").is_dir()


def test_import_prs_refuses_other_lock(tool, settings, tmp_path, monkeypatch):
    (tmp_path / "ref/ngs_ui").mkdir(parents=True)
    monkeypatch.setenv("NGS_UI_BIOTOOLS_DIR", str(tmp_path / "ref/ngs_ui"))
    project = research_project(tmp_path)
    home = tmp_path / "home"
    (home / "data").mkdir(parents=True)
    (home / "data/prs_config.json").write_text("{}")
    with pytest.raises(SystemExit):
        tool.import_prs(home, project, apply=True, force=False)


def test_import_containers_copies_and_rewrites_somatic(tool, settings, tmp_path, monkeypatch):
    ref = tmp_path / "ref"
    (ref / "ngs_ui").mkdir(parents=True)
    monkeypatch.setenv("NGS_UI_BIOTOOLS_DIR", str(ref / "ngs_ui"))
    old = tmp_path / "nextflow_containers"
    old.mkdir()
    (old / "vep_115.sif").write_text("vep")
    (old / "other.sif").write_text("other")
    monkeypatch.setattr(default_paths, "CONTAINER_FALLBACK_DIRS", (str(old),))
    home = tmp_path / "home"
    (home / "data").mkdir(parents=True)
    cfg = {"vep_command": ["apptainer", "exec", "--bind", "/home:/home", f"{old}/vep_115.sif", "vep"],
           "x_command": ["apptainer", "exec", f"{old}/other.sif"],
           "gatk_command": ["apptainer", "exec", f"{old}/gatk_4.6.2.0.sif"],
           "reference": f"{ref}/Homo_sapiens_assembly38.fasta"}
    (home / "data/somatic_config.json").write_text(json.dumps(cfg))
    assert tool.import_containers(home, apply=True, force=False) == 0
    assert (ref / "ngs_ui/containers/vep_115.sif").read_text() == "vep"
    new = json.loads((home / "data/somatic_config.json").read_text())
    assert new["vep_command"] == ["apptainer", "exec", "--bind", "/home:/home,${binds}",
                                  "${containers_dir}/vep_115.sif", "vep"]
    assert new["x_command"][-1] == f"{old}/other.sif"               # not ours: left alone
    assert new["gatk_command"][-1] == f"{old}/gatk_4.6.2.0.sif"     # not available: left alone
    assert new["reference"] == "${ref_dir}/Homo_sapiens_assembly38.fasta"
