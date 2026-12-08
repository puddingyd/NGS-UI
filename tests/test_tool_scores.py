"""Score-only refresh must use the same values as the complete SNV payload."""
import json

import pytest

from app import config
from app.services import sample_loader, sample_layout


@pytest.fixture
def sample(tmp_path, monkeypatch):
    monkeypatch.setattr(config, "LEGACY_TERTIARY_OUTPUT_ROOT", tmp_path)
    monkeypatch.setattr(config, "PIPELINE_OUT_ROOT", tmp_path / "pipeline")
    monkeypatch.setattr(config, "LEGACY_PIPELINE_OUT_ROOT", tmp_path / "old_pipeline")
    root = tmp_path / "S1"
    for version in ("default", "other"):
        d = root / "analyses" / version
        d.mkdir(parents=True)
        (d / "analysis.json").write_text(json.dumps({"hpo": []}))
    (root / "sample_metadata.json").write_text(json.dumps({"active_analysis": "other"}))
    return root


def test_tool_scores_reads_only_requested_sidecars(sample, monkeypatch):
    d = sample / "analyses" / "default"
    sample_layout.scoped_file(d, "S1", "exomiser_results.tsv", for_write=True).write_text(
        "VARIANT_ID\tEXOMISER_GENE_COMBINED_SCORE\tEXOMISER_GENE_PHENO_SCORE\tEXOMISER_VARIANT_SCORE\tEXOMISER_RANK\n"
        "1-10-A-G\t0.87\t0.9\t0.75\t3\n"
    )
    sample_layout.scoped_file(d, "S1", "lirical_results.tsv", for_write=True).write_text(
        "VARIANT_ID\tLIRICAL_VARIANT_SCORE\tRANK_LIRICAL_VARIANT\tDISEASE_NAME\tDISEASE_CURIE\n"
        "1-10-A-G\t92\t2\tDisease\tOMIM:123\n"
        "1-20-C-T\t30\t8\tOther\tOMIM:456\n"
    )
    monkeypatch.setattr(sample_loader, "load_sample", lambda *a, **k: pytest.fail("must not reload sample"))
    result = sample_loader.load_tool_scores("S1", "default")
    assert result == {
        "sample_id": "S1", "version": "default", "variants": {
            "1-10-A-G": {
                "total_score_exomiser_variant": 87, "pheno_score_exomiser": 90,
                "exomiser_variant_score": 75, "rank_exomiser_variant": 3,
                "lirical_variant_score": 92, "rank_lirical_variant": 2,
                "lirical_disease_name": "Disease", "lirical_disease_curie": "OMIM:123",
            },
            "1-20-C-T": {
                "lirical_variant_score": 30, "rank_lirical_variant": 8,
                "lirical_disease_name": "Other", "lirical_disease_curie": "OMIM:456",
            },
        },
    }
    assert sample_loader.load_tool_scores("S1", "other")["variants"] == {}
    assert sample_loader.load_tool_scores("S1")["version"] == "other"
    assert sample_loader.load_tool_scores("S1", "nonexistent") is None
    with pytest.raises(ValueError):
        sample_loader.load_tool_scores("S1", "../other")
    assert json.loads((sample / "sample_metadata.json").read_text())["active_analysis"] == "other"


def test_tool_scores_legacy_layout(sample):
    root = sample.parent / "S2"
    root.mkdir()
    (root / "sample_metadata.json").write_text("{}")
    (root / "lirical_results.tsv").write_text("VARIANT_ID\tLIRICAL_VARIANT_SCORE\n1-1-A-C\t42\n")
    result = sample_loader.load_tool_scores("S2")
    assert result["version"] is None
    assert result["variants"]["1-1-A-C"]["lirical_variant_score"] == 42
