import csv
import importlib.util
from pathlib import Path


SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "annotate_spliceai.py"
SPEC = importlib.util.spec_from_file_location("annotate_spliceai", SCRIPT)
spliceai = importlib.util.module_from_spec(SPEC)
assert SPEC and SPEC.loader
SPEC.loader.exec_module(spliceai)


def test_spliceai_merge_writes_only_spliceai_max(tmp_path):
    annotations = {("1", "100", "A", "G"): "0.7000"}
    tsv = tmp_path / "sample.tsv"
    tsv.write_text("CHROM\tPOS\tREF\tALT\n1\t100\tA\tG\n", encoding="utf-8")
    assert spliceai.merge_into_tsv(tsv, tsv, annotations) == (1, 1)
    with tsv.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        row = next(reader)
        assert reader.fieldnames == ["CHROM", "POS", "REF", "ALT", "SPLICEAI_MAX"]
    assert row["SPLICEAI_MAX"] == "0.7000"


def test_spliceai_sites_use_final_review_predicate_including_clinvar_change(tmp_path):
    tsv = tmp_path / "working.tsv"
    fields = [
        "CHROM", "POS", "REF", "ALT", "GNOMAD_G_AF", "DP",
        "CLINVAR_SIG", "CLINVAR_CHANGE",
    ]
    rows = [
        ["chr1", "10", "A", "G", "0.001", "30", "", ""],
        ["chr1", "20", "C", "T", "0.2", "30", "", ""],
        ["chr1", "30", "G", "A", "0.2", "30", "Pathogenic", ""],
        ["chr1", "40", "T", "C", "0.2", "30", "", "UP_TO_PLP"],
        ["chr1", "50", "A", "C", "0.001", "10", "", "UP_TO_PLP"],
        ["chr1", "60", "A", "T", "0.01", "30", "", ""],
    ]
    with tsv.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        writer.writerows(rows)
    sites = tmp_path / "sites.vcf"

    count, dropped = spliceai.tsv_to_sites(
        tsv,
        sites,
        test_type="WES",
        candidate_bed=None,
    )

    assert count == 3
    assert dropped == 3
    records = [
        line for line in sites.read_text(encoding="utf-8").splitlines()
        if not line.startswith("#")
    ]
    assert [line.split("\t")[1] for line in records] == ["10", "30", "40"]


def test_batch_looks_up_once_on_union_and_matches_single_runs(tmp_path, monkeypatch):
    import argparse
    fields = ["CHROM", "POS", "REF", "ALT", "GENE", "GNOMAD_G_AF", "DP", "CLINVAR_SIG", "CLINVAR_CHANGE"]
    samples = {"S1": [["chr1", "10", "A", "G", "G1"], ["chr1", "20", "C", "T", "G2"]],
               "S2": [["chr1", "10", "A", "G", "G1"], ["chr2", "5", "G", "A", "G3"]]}
    calls = []

    def fake_lookup(sites, **_kwargs):
        calls.append(sorted(sites))
        return {key: int(key[1]) / 100 for key in sites}

    monkeypatch.setattr(spliceai.spliceai_lookup, "lookup", fake_lookup)
    single_dir, batch_dir = tmp_path / "single", tmp_path / "batch"
    for directory in (single_dir, batch_dir):
        directory.mkdir()
        for sid, rows in samples.items():
            with (directory / f"{sid}.tsv").open("w", newline="") as handle:
                writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
                writer.writerow(fields)
                writer.writerows([r + ["0.001", "30", "", ""] for r in rows])
    args = argparse.Namespace(workdir=None, spliceai_snv="snv.vcf.gz", spliceai_indel="indel.vcf.gz")
    for sid in samples:
        path = single_dir / f"{sid}.tsv"
        spliceai.annotate_items([{"in": path, "out": path, "test_type": "WES", "label": ""}], args, candidate_bed=None)
    assert len(calls) == 2
    calls.clear()
    items = [{"in": batch_dir / f"{sid}.tsv", "out": batch_dir / f"{sid}.tsv", "test_type": "WES", "label": sid}
             for sid in samples]
    spliceai.annotate_items(items, args, candidate_bed=None)
    assert [[k[1] for k in c] for c in calls] == [["10", "20", "5"]]   # one lookup, union of unique sites
    for sid in samples:
        assert (batch_dir / f"{sid}.tsv").read_bytes() == (single_dir / f"{sid}.tsv").read_bytes()
    assert "0.0500" in (batch_dir / "S2.tsv").read_text()


def test_collect_site_genes_keeps_every_rows_gene(tmp_path):
    tsv = tmp_path / "w.tsv"
    tsv.write_text("CHROM\tPOS\tREF\tALT\tGENE\tGNOMAD_G_AF\tDP\n"
                   "chr6\t26204665\tC\tT\tH2BC7\t0.0001\t30\n"
                   "chr6\t26204665\tC\tT\tH4C5\t0.0001\t30\n", encoding="utf-8")
    sites, dropped = spliceai.collect_site_genes(tsv, test_type="WES", candidate_bed=None)
    assert dropped == 0 and sites == {("chr6", 26204665, "C", "T"): {"H2BC7", "H4C5"}}
