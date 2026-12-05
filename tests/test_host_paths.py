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


def test_overlay_and_gene_index_stay_current_when_the_raw_path_changes(tmp_path):
    """Moving the tertiary root to /datalake_* must not drop the annotations."""
    import os
    import sqlite3
    from app.services import snv_gene_index, snv_overlay

    old = tmp_path / "home_lake" / "S" / "03_acmg"
    old.mkdir(parents=True)
    raw = old / "S.snv_indel.acmg.tsv"
    raw.write_text("CHROM\tPOS\n")
    new = tmp_path / "lake"
    os.symlink(tmp_path / "home_lake", new)        # stands in for the bind mount
    meta = {**snv_overlay.source_signature(raw), "schema_version": snv_overlay.SCHEMA_VERSION}
    for name in ("overlay.sqlite", "index.sqlite"):
        with sqlite3.connect(tmp_path / name) as conn:
            conn.execute("CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT)")
            conn.executemany("INSERT INTO meta VALUES (?, ?)", meta.items())
    with sqlite3.connect(tmp_path / "index.sqlite") as conn:
        conn.execute("UPDATE meta SET value=? WHERE key='schema_version'", (snv_gene_index.SCHEMA_VERSION,))
        conn.execute("UPDATE meta SET value='/home/datalake_Intermediate/x' WHERE key='source_path'")
    with sqlite3.connect(tmp_path / "overlay.sqlite") as conn:
        conn.execute("UPDATE meta SET value='/home/datalake_Intermediate/x' WHERE key='source_path'")
    moved = new / "S" / "03_acmg" / "S.snv_indel.acmg.tsv"
    assert snv_overlay.is_current(moved, tmp_path / "overlay.sqlite")
    assert snv_gene_index.is_current(moved, tmp_path / "index.sqlite")
    raw.write_text("CHROM\tPOS\nchanged\n")
    assert not snv_overlay.is_current(moved, tmp_path / "overlay.sqlite")
