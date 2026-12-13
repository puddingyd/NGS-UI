"""New default roots, WES reanalysis pairing, and optional first-time index scan."""
import json
import os
from pathlib import Path
import subprocess
import sys

import pytest

from backend.app.services import secondary_analysis as secondary


def test_default_input_roots_and_old_mount_fallback(tmp_path):
    # Import fresh config without machine-specific deployment overrides.
    env = {**os.environ, "NGS_UI_HOME": str(tmp_path), "NGS_UI_DATA_ROOT": str(tmp_path / "data")}
    for key in ("NGS_UI_DRAGEN_VCF_ROOTS", "NGS_UI_SECONDARY_WES_FASTQ_ROOTS",
                "NGS_UI_SECONDARY_WGS_FASTQ_ROOTS"):
        env.pop(key, None)
    for old_mount in (False, True):
        script = f"""
import json
from backend.app.services import host_paths
host_paths._mounted = lambda p: {old_mount!r} and p.startswith('/home/')
from backend.app import config
print(json.dumps({{
    'dragen': list(map(str, config.DRAGEN_VCF_ROOTS)),
    'wes': list(map(str, config.SECONDARY_WES_FASTQ_ROOTS)),
    'wgs': list(map(str, config.SECONDARY_WGS_FASTQ_ROOTS)),
}}))
"""
        data = json.loads(subprocess.check_output([sys.executable, "-c", script], env=env, text=True))
        raw = "/home/datalake_Raw" if old_mount else "/datalake_Raw/datalake_Raw"
        intermediate = "/home/datalake_Intermediate" if old_mount else "/datalake_Intermediate"
        assert data["dragen"] == [f"{raw}/Novaseq"]
        assert data["wes"] == [
            f"{raw}/NextSeq2000", f"{raw}/Other/Reanalysis",
            "/datalake_Raw/Other/Reanalysis", f"{intermediate}/Other/Reanalysis",
        ]
        assert data["wgs"] == [f"{raw}/Novaseq"]


def test_intermediate_reanalysis_pair_and_dgx_path(tmp_path, monkeypatch):
    root = tmp_path / "datalake_Intermediate" / "Other" / "Reanalysis"
    folder = root / "20261210" / "SYNTHETIC"
    folder.mkdir(parents=True)
    paths = [folder / f"original.R{i}.clean.fastq.gz" for i in (1, 2)]
    for p in paths:
        p.touch()
    monkeypatch.setattr(secondary, "SECONDARY_WES_FASTQ_ROOTS", [root])
    rows = secondary.list_wes_fastqs(paths=paths)
    assert len(rows) == 1
    assert rows[0]["sample_id"] == "SYNTHETIC"
    assert rows[0]["source_sample_id"] == "original"
    assert rows[0]["fastq_1"] == str(paths[0])
    assert secondary._server_path_to_dgx(
        "/home/datalake_Intermediate/Other/Reanalysis/SYNTHETIC/original.R1.clean.fastq.gz"
    ) == "/datalake_Intermediate/Other/Reanalysis/SYNTHETIC/original.R1.clean.fastq.gz"


def test_new_root_missing_before_first_scan_but_not_after(tmp_path, monkeypatch):
    from backend.app import config
    from backend.app.services import file_index
    existing = tmp_path / "existing"
    existing.mkdir()
    optional = tmp_path / "Reanalysis"
    monkeypatch.setattr(config, "SECONDARY_REANALYSIS_INTERMEDIATE_ROOT", optional)
    roots = dict(wes=[existing, optional], wgs=[], dragen=[], inhouse=[], dragen_bam=[], inhouse_bam=[])
    _, _, scanned, _, _ = file_index.discover(roots, None)
    assert scanned == [str(existing)]
    optional.mkdir()
    _, _, scanned, _, _ = file_index.discover(roots, None)
    assert str(optional) in scanned
    optional.rmdir()
    with pytest.raises(OSError):
        file_index.discover(roots, {"scanned_roots": scanned})
