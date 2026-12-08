import json

from app import config
from app.workers import exomiser_lirical


def test_worker_skips_before_vcf_preparation_without_hpo(tmp_path, monkeypatch):
    monkeypatch.setattr(config, "LEGACY_TERTIARY_OUTPUT_ROOT", tmp_path)
    monkeypatch.setattr(config, "PIPELINE_OUT_ROOT", tmp_path / "pipeline")
    monkeypatch.setattr(config, "LEGACY_PIPELINE_OUT_ROOT", tmp_path / "old_pipeline")

    sample_dir = tmp_path / "S1"
    analysis_dir = sample_dir / "analyses" / "default"
    analysis_dir.mkdir(parents=True)
    (sample_dir / "sample_metadata.json").write_text(
        json.dumps({"active_analysis": "default", "genome_build": "hg38"}),
        encoding="utf-8",
    )
    (analysis_dir / "analysis.json").write_text(
        json.dumps({"hpo": [], "selected_panels": [{"name": "panel"}]}),
        encoding="utf-8",
    )

    updates = []
    monkeypatch.setattr(
        exomiser_lirical.job_store,
        "update",
        lambda job_id, patch: updates.append((job_id, patch)) or patch,
    )
    monkeypatch.setattr(
        exomiser_lirical.vcf_writer,
        "needs_rebuild",
        lambda sample_id: (_ for _ in ()).throw(AssertionError("VCF preparation must be skipped")),
    )

    result = exomiser_lirical.run_exomiser_lirical("job-1", "S1")

    assert result["status"] == "succeeded"
    assert result["step"] == "skipped:no-hpo"
    assert result["skipped"] is True
    assert updates == [("job-1", result)]


def test_exomiser_command_uses_this_hosts_data_directory(tmp_path, monkeypatch):
    # application.properties may name another machine's path; the command
    # must point Exomiser at this host's copy.
    home = tmp_path / "exomiser-cli-14.1.0"
    monkeypatch.setenv("EXOMISER_HOME", str(home))
    for name in ("EXOMISER_DATA_DIR", "EXOMISER_DATA_HG38", "EXOMISER_PROPS", "EXOMISER_JAR"):
        monkeypatch.delenv(name, raising=False)
    cmd = exomiser_lirical.exomiser_command(tmp_path / "a.yml")
    assert f"-Dexomiser.data-directory={home / 'data'}" in cmd
    assert f"-Dspring.config.location={home / 'application.properties'}" in cmd
    assert cmd.index(f"-Dexomiser.data-directory={home / 'data'}") < cmd.index("-jar")
    assert config.EXOMISER_DATA_HG38 == home / "data" / "2508_hg38"

    monkeypatch.setenv("EXOMISER_DATA_DIR", str(tmp_path / "other"))
    assert f"-Dexomiser.data-directory={tmp_path / 'other'}" in exomiser_lirical.exomiser_command(tmp_path / "a.yml")
    assert config.EXOMISER_DATA_HG38 == tmp_path / "other" / "2508_hg38"


def test_worker_keeps_queued_version_even_if_active_changes(tmp_path, monkeypatch):
    monkeypatch.setattr(config, "LEGACY_TERTIARY_OUTPUT_ROOT", tmp_path)
    monkeypatch.setattr(config, "PIPELINE_OUT_ROOT", tmp_path / "pipeline")
    monkeypatch.setattr(config, "LEGACY_PIPELINE_OUT_ROOT", tmp_path / "old_pipeline")
    monkeypatch.setattr(config, "DATA_ROOT", tmp_path / "data")
    root = tmp_path / "S1"
    for version, hpo in (("default", "HP:0000001"), ("other", "HP:0000002")):
        d = root / "analyses" / version
        d.mkdir(parents=True)
        (d / "analysis.json").write_text(json.dumps({"hpo": [{"phenotype": hpo}]}))
    meta_path = root / "sample_metadata.json"
    meta_path.write_text(json.dumps({"active_analysis": "other", "genome_build": "hg38"}))
    vcf = root / "fake.vcf.gz"
    vcf.touch()
    monkeypatch.setattr(exomiser_lirical.job_store, "read", lambda _: {"version": "default"})
    monkeypatch.setattr(exomiser_lirical.job_store, "update", lambda _, patch: patch)
    monkeypatch.setattr(exomiser_lirical.vcf_writer, "needs_rebuild", lambda _: False)
    monkeypatch.setattr(exomiser_lirical.vcf_writer, "vcf_path_for", lambda _: vcf)
    seen = []
    def exo_render(template, work_dir, sample_id, vcf, hpo, assembly):
        seen.append((work_dir, hpo))
        return work_dir / "exo.yml", work_dir / "exo.tsv"
    def lir_render(template, work_dir, sample_id, vcf, hpo):
        seen.append((work_dir, hpo))
        return work_dir / "lir.yml"
    monkeypatch.setattr(exomiser_lirical, "_render_exomiser_yml", exo_render)
    monkeypatch.setattr(exomiser_lirical, "_render_lirical_yaml", lir_render)
    monkeypatch.setattr(exomiser_lirical, "_run", lambda *a, **k: 0)
    result = exomiser_lirical.run_exomiser_lirical("job-1", "S1")
    default = root / "analyses" / "default"
    assert seen == [(default, ["HP:0000001"]), (default, ["HP:0000001"])]
    assert result["status"] == "succeeded"
    assert any(default.glob("*exomiser_results.tsv"))
    assert any(default.glob("*lirical_results.tsv"))
    assert not list((root / "analyses" / "other").glob("*results.tsv"))
    assert json.loads(meta_path.read_text())["active_analysis"] == "other"
