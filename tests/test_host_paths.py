"""Datalake paths: shared /datalake_* mounts with fallback to /home/datalake_*."""
from pathlib import Path

import pytest

from app.services import host_paths, tertiary_workspace


@pytest.fixture
def mounts(monkeypatch):
    present = set()
    monkeypatch.setattr(host_paths, "_mounted", lambda prefix: prefix in present)
    return present


def test_canonical_rewrites_whole_components_only():
    assert host_paths.canonical("/home/datalake_Intermediate/pipeline/x") == "/datalake_Intermediate/pipeline/x"
    assert host_paths.canonical("/home/datalake_Raw/Novaseq/a.vcf.gz") == "/datalake_Raw/datalake_Raw/Novaseq/a.vcf.gz"
    assert host_paths.canonical("/home/datalake_Intermediate_old/x") == "/home/datalake_Intermediate_old/x"
    assert host_paths.canonical("/home/pipeline/reference") == "/home/pipeline/reference"


def test_localize_follows_what_is_mounted(mounts):
    old = "/home/datalake_Intermediate/pipeline/tertiary_output/S/03_acmg/S.tsv"
    new = "/datalake_Intermediate/pipeline/tertiary_output/S/03_acmg/S.tsv"
    mounts.update({"/home/datalake_Intermediate", "/datalake_Intermediate"})
    assert host_paths.localize(old) == old and host_paths.localize(new) == new   # DGM, both
    mounts.discard("/home/datalake_Intermediate")
    assert host_paths.localize(old) == new                                        # B200
    assert host_paths.localize(Path(old)) == Path(new)
    mounts.clear()
    mounts.add("/home/datalake_Intermediate")
    assert host_paths.localize(new) == old                                        # not moved yet
    mounts.add("/home/datalake_Raw")
    assert host_paths.localize("/datalake_Raw/datalake_Raw/Novaseq/x") == "/home/datalake_Raw/Novaseq/x"
    assert host_paths.localize("") == "" and host_paths.localize(None) is None
    assert host_paths.localize("/home/pipeline/x") == "/home/pipeline/x"


def test_host_default_prefers_shared_mount_and_falls_back(mounts):
    spec = "/datalake_Raw/datalake_Raw/Novaseq:/datalake_Intermediate/n102968"
    mounts.update({"/home/datalake_Raw", "/home/datalake_Intermediate"})
    assert host_paths.host_default(spec) == "/home/datalake_Raw/Novaseq:/home/datalake_Intermediate/n102968"
    mounts.update({"/datalake_Raw/datalake_Raw", "/datalake_Intermediate"})
    assert host_paths.host_default(spec) == spec
    mounts.clear()
    assert host_paths.host_default(spec) == spec


def test_tertiary_config_binds_mounted_datalake(tmp_path, monkeypatch):
    lake = tmp_path / "datalake_Intermediate"
    (lake / "pipeline").mkdir(parents=True)
    (tmp_path / "empty_mount_point").mkdir()
    monkeypatch.setattr(tertiary_workspace, "DATALAKE_MOUNTS", (str(lake), str(tmp_path / "missing"), str(tmp_path / "empty_mount_point")))
    source = tmp_path / "source.config"
    source.write_text("process {}\n")
    text = tertiary_workspace.nextflow_config(source, tmp_path / "work", "nckuh", "job1").read_text()
    assert f"--bind {lake}:{lake}" in text and "missing" not in text and "empty_mount_point" not in text
    assert f".contains(' {lake} ')" in text


def test_empty_mount_point_is_not_mounted(tmp_path):
    host_paths.clear_cache()
    (tmp_path / "empty").mkdir()
    (tmp_path / "full" / "x").mkdir(parents=True)
    assert not host_paths._mounted(str(tmp_path / "empty"))
    assert host_paths._mounted(str(tmp_path / "full"))
    assert not host_paths._mounted(str(tmp_path / "missing"))
    host_paths.clear_cache()
