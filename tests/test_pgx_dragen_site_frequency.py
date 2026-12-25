"""Synthetic only: DRAGEN PGx site / star allele frequency script."""
import csv
import importlib.util
import json
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("pgx_freq", ROOT / "scripts/pgx_compare/dragen_site_frequency.py")
freq = importlib.util.module_from_spec(spec)
spec.loader.exec_module(freq)

SITE = {"gene": "CYP2C19", "chrom": "chr10", "pos": 100, "ref": "C", "alts": ["T"], "key": "chr10:100",
        "rsid": "rs1", "hgvs": "g.100C>T", "alleles": {"T": ["*17"]}}


def rec(line):
    return freq.parse_record(line)


def test_classify_variant_block_and_missing():
    assert freq.classify(SITE, [rec("chr10\t100\tC\tT,<NON_REF>\tPASS\t.\t0/1")]) == \
        {"state": "alt", "alleles": ["REF", "T"], "filter": "PASS"}
    assert freq.classify(SITE, [rec("chr10\t90\tA\t<NON_REF>\tPASS\t120\t0/0")])["state"] == "ref"
    assert freq.classify(SITE, [rec("chr10\t90\tA\t<NON_REF>\tLowGQ\t120\t0/0")])["state"] == "filtered"
    assert freq.classify(SITE, [rec("chr10\t100\tC\tT,<NON_REF>\tLowGQ\t.\t1/1")]) == \
        {"state": "filtered", "alleles": ["T", "T"], "filter": "LowGQ"}
    assert freq.classify(SITE, [])["state"] == "nodata"
    assert freq.classify(SITE, [rec("chr10\t98\tACCG\tA,<NON_REF>\tPASS\t.\t0/1")])["state"] == "overlap"
    assert freq.classify(SITE, [rec("chr10\t100\tC\tT,<NON_REF>\tPASS\t.\t./.")])["state"] == "nocall"
    # different base, longer REF re-expressed against the site REF, haploid chrX
    assert freq.classify(SITE, [rec("chr10\t100\tC\tG,<NON_REF>\tPASS\t.\t0/1")])["alleles"] == ["REF", "G"]
    assert freq.classify(SITE, [rec("chr10\t100\tCA\tTA,<NON_REF>\tPASS\t.\t0/1")])["alleles"] == ["REF", "T"]
    assert freq.classify(SITE, [rec("chr10\t100\tCAT\tC,<NON_REF>\tPASS\t.\t0/1")])["alleles"] == ["REF", "CAT>C"]
    assert freq.classify(SITE, [rec("chr10\t100\tC\tT,<NON_REF>\tPASS\t.\t1")])["alleles"] == ["T"]


def test_split_and_no_result():
    assert freq.split_diplotype("*10+*36/*10") == ["*10+*36", "*10"]
    assert freq.split_diplotype("B") == ["B"]
    assert freq.no_result("Unknown/Unknown") and freq.no_result("") and not freq.no_result("*1/*2")


def _write(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj) if not isinstance(obj, str) else obj)


def test_main_end_to_end(tmp_path, monkeypatch):
    sites = {"source": "PharmCAT v3.2.0", "definition_version": "2026-02-09-10-28", "genes": {
        "CYP2C19": {"sites": [{"chrom": "chr10", "pos": 100, "rsid": "rs1", "hgvs": "g.100C>T", "ref": "C",
                                "alts": ["T"], "alleles": {"T": ["*17"]}},
                               {"chrom": "chr10", "pos": 200, "rsid": "rs2", "hgvs": "g.200G>A", "ref": "G",
                                "alts": ["A"], "alleles": {"A": ["*2"]}}]},
        "G6PD": {"sites": [{"chrom": "chrX", "pos": 50, "rsid": "rs3", "hgvs": "g.50G>A", "ref": "G",
                            "alts": ["A"], "alleles": {"A": ["Mahidol"]}}]}}}
    _write(tmp_path / "sites.json", sites)
    query = {
        "S1": "chr10\t100\tC\tT,<NON_REF>\tPASS\t.\t0/1\nchr10\t150\tA\t<NON_REF>\tPASS\t300\t0/0\nchrX\t50\tG\tA,<NON_REF>\tPASS\t.\t1\n",
        "S2": "chr10\t100\tC\tT,<NON_REF>\tPASS\t.\t1/1\nchr10\t200\tG\tA,<NON_REF>\tLowGQ\t.\t0/1\nchrX\t40\tG\t<NON_REF>\tPASS\t60\t0/0\n",
    }
    rows = []
    for sid, text in query.items():
        _write(tmp_path / f"{sid}.q", text)
        _write(tmp_path / f"{sid}.gvcf.gz", "x")
        _write(tmp_path / f"{sid}.targeted.json", {"sampleId": sid, "starAlleleDatabaseSource": "DB",
                                                   "locusAnnotations": [{"gene": "CYP2C19", "genotype": "*1/*17" if sid == "S1" else "*17/*17",
                                                                         "phenotypeDatabaseAnnotation": "Rapid" if sid == "S1" else "Ultrarapid"}],
                                                   "cyp2d6": {"genotype": "*1/*2;*1/*3"}})
        rows.append({"sample": sid, "gvcf": str(tmp_path / f"{sid}.gvcf.gz"), "targeted": str(tmp_path / f"{sid}.targeted.json")})
    with open(tmp_path / "recall.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["sample", "gvcf", "targeted"], delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    bindir = tmp_path / "bin"
    bindir.mkdir()
    fake = bindir / "bcftools"
    fake.write_text('#!/bin/sh\nfor a; do last="$a"; done\ncat "${last%.gvcf.gz}.q"\n')
    fake.chmod(0o755)
    monkeypatch.setenv("PATH", f"{bindir}{os.pathsep}{os.environ['PATH']}")
    out = tmp_path / "out"
    assert freq.main(["--recall", str(tmp_path / "recall.tsv"), "--sites", str(tmp_path / "sites.json"),
                      "--out", str(out), "--jobs", "2"]) == 0
    with open(out / "site_frequency.tsv") as fh:
        by = {r["pos"]: r for r in csv.DictReader(fh, delimiter="\t")}
    assert by["100"]["carriers"] == "2" and by["100"]["homozygous"] == "1" and by["100"]["af"] == "0.750000"
    assert by["200"]["called"] == "1" and by["200"]["filtered_with_alt"] == "1" and by["200"]["nodata"] == "0" and by["200"]["carriers"] == "0"
    assert by["50"]["alleles_called"] == "3" and by["50"]["af"] == f"{1/3:.6f}"
    md = (out / "dragen_pgx_frequency.md").read_text()
    assert "*17" in md and "S1" not in md and "多個可能結果 2" in md and "Ultrarapid" in md
    assert len(list((out / "obs").glob("*.json"))) == 2
    # report-only reuses the saved observations
    fake.write_text("#!/bin/sh\nexit 1\n")
    assert freq.main(["--recall", str(tmp_path / "recall.tsv"), "--sites", str(tmp_path / "sites.json"),
                      "--out", str(out), "--report-only"]) == 0
    assert (out / "dragen_pgx_frequency.md").read_text().count("## ") == md.count("## ")
