"""Synthetic only: batch DRAGEN vs in-house PGx comparison script."""
import importlib.util
import json
from pathlib import Path

from app.services import sample_layout

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("pgx_batch", ROOT / "scripts/pgx_compare/batch_concordance.py")
batch = importlib.util.module_from_spec(spec)
spec.loader.exec_module(batch)


def test_site_info_reads_position_and_filter():
    pos, filters, ident = batch.site_info({"id": "chr10:94942255:G:A:0/0:0:15:LowGQ", "alleleIds": "*33"})
    assert pos == 94942255 and filters == ["LowGQ"]
    assert batch.site_info({"id": "chr10_94942255_G_A:0/0:30:40:PASS"})[1] == []
    assert batch.site_info({"id": "synthetic:LowGQ"})[0] is None


def _case(tmp_path, monkeypatch, sid, source_id, ours, theirs, site, call):
    post = tmp_path / sid
    post.mkdir(parents=True)
    vcf = tmp_path / f"run/vcf.gz/{source_id}.hard-filtered.vcf.gz"
    vcf.parent.mkdir(parents=True, exist_ok=True)
    vcf.touch()
    target = tmp_path / f"run/other/{source_id}/germline_seq/{source_id}.targeted.json"
    target.parent.mkdir(parents=True)
    target.write_text(json.dumps({"sampleId": source_id, "genomeBuild": "hg38", "locusAnnotations": [{
        "gene": "CYP2C9", "genotype": theirs, "genotypeQuality": 0,
        "missingVariantSites": [{"id": site, "alleleIds": "*33"}]}]}))
    report = {"pharmcatVersion": "3.2.0", "dataVersion": "2026-02-09",
              "matcherMetadata": {"sampleId": source_id, "genomeBuild": "GRCh38.p14"},
              "genes": {"CYP2C9": {"sourceDiplotypes": [{"label": ours}],
                                   "variants": [{"chromosome": "chr10", "position": 94942255,
                                                 "referenceAllele": "G", "call": call, "alleles": ["*33"]}]}}}
    (post / "report.json").write_text(json.dumps(report))
    return {"pipeline_type": "dragen", "source_sample_id": source_id, "source_vcf_path": str(vcf)}


def test_batch_counts_discordance_and_filtered_site(tmp_path, monkeypatch, capsys):
    sources = {
        "A-dragen": _case(tmp_path, monkeypatch, "A-dragen", "A", "*1/*33", "*1/*1",
                          "chr10:94942255:G:A:0/0:0:15:LowGQ", "G/A"),
        "B-dragen": _case(tmp_path, monkeypatch, "B-dragen", "B", "*1/*1", "*1/*1",
                          "chr10:94942255:G:A:0/0:30:20:PASS", "G/G"),
        "C-nckuh": {"pipeline_type": "inhouse", "source_sample_id": "C"},
    }
    monkeypatch.setattr(sample_layout, "iter_sample_ids", lambda: iter(sources))
    monkeypatch.setattr(sample_layout, "_pipeline_source", lambda sid: sources.get(sid, {}))
    monkeypatch.setattr(sample_layout, "source_sample_id", lambda sid: sources[sid]["source_sample_id"])
    monkeypatch.setattr(sample_layout, "state_file", lambda sid, name, **kw: tmp_path / sid / f"x.{name}")
    monkeypatch.setattr(sample_layout, "pharmcat_json", lambda sid: tmp_path / sid / "report.json")
    monkeypatch.setattr(sample_layout, "pgx_tsv", lambda sid: tmp_path / sid / "missing.tsv")
    out = tmp_path / "out"
    assert batch.main(["--backend", str(ROOT / "backend"), "--out", str(out), "--workers", "2"]) == 0
    text = capsys.readouterr().out
    assert "比對 2 例" in text
    summary = json.loads((out / "summary.json").read_text())
    assert summary["by_gene"]["CYP2C9"] == {"different": 1, "same": 1}
    assert summary["explained_by_dragen_filtered_site"] == {"CYP2C9": 1}
    assert summary["skipped"] == {"not_dragen": 1}
    assert (out / "discordant_samples.tsv").read_text().splitlines()[1] == "A-dragen\tCYP2C9"
    rows = (out / "per_gene.tsv").read_text().splitlines()
    assert any("chr10:94942255 G/A" in r and "LowGQ" in r for r in rows)
