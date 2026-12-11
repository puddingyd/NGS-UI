import gzip
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts" / "pgx_compare"))
import inventory_dragen_pgx as inv  # noqa: E402


def _touch(path, text=""):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)


def _case(run, sid, *, bam=True, targeted=True, gvcf=True, sample=None):
    _touch(run / "vcf.gz" / f"{sid}.hard-filtered.vcf.gz")
    _touch(run / "vcf.gz" / f"{sid}.hard-filtered.vcf.gz.tbi")
    if bam:
        _touch(run / "bam" / f"{sid}.bam")
        _touch(run / "bam" / f"{sid}.bam.bai")
    if targeted:
        _touch(run / "other" / sid / "germline_seq" / f"{sid}.targeted.json", json.dumps({
            "sampleId": sample or sid, "genomeBuild": "hg38",
            "locusAnnotations": [{"gene": "CYP2C9", "starAlleleDatabaseSource": "DB1"}],
            "cyp2d6": {"genotype": "*1/*2"}}))
    if gvcf:
        g = run / "other" / sid / "germline_seq" / f"{sid}.hard-filtered.gvcf.gz"
        g.parent.mkdir(parents=True, exist_ok=True)
        with gzip.open(g, "wt") as fh:
            fh.write('##fileformat=VCFv4.2\n##DRAGENVersion=<ID=dragen,Version="SW: 4.2.4">\n'
                     '##FILTER=<ID=LowGQ,Description="x">\n##FILTER=<ID=PASS,Description="y">\n'
                     f'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sid}\nchr1\t1\n')
        _touch(Path(str(g) + ".tbi"))


def test_inventory(tmp_path, capsys):
    raw = tmp_path / "Novaseq"
    _case(raw / "20260101_A", "26T00001")
    _case(raw / "20260301_B", "26T00001")          # newer run of the same ID
    _case(raw / "20260101_A", "26T00002", bam=False)
    _case(raw / "20260101_A", "25G00003", sample="other")
    _touch(raw / "20260101_A" / "vcf.gz" / "26T00004.repeats.hard-filtered.vcf.gz")  # not a sample
    tert = tmp_path / "tertiary"
    _touch(tert / "26T00001-dragen" / "08_postprocessing" / "26T00001-dragen.pipeline_source.json",
           json.dumps({"pipeline_type": "dragen", "source_sample_id": "26T00001"}))
    _touch(tert / "26T00001-dragen" / "07_pgx" / "26T00001.pharmcat.report.json", "{}")
    out = tmp_path / "out"
    assert inv.main(["--root", str(raw), "--tertiary-root", str(tert), "--out", str(out)]) == 0
    summary = json.loads((out / "summary.json").read_text())
    assert summary["sample_ids"] == 3 and summary["case_rows"] == 4
    assert summary["recall_ready"] == 2 and summary["recall_list"] == 1   # 25G mismatched sample
    assert summary["published_07_pgx"] == 1
    assert summary["dragen_version"] == {"SW: 4.2.4": 3}
    assert summary["gvcf_filters"] == {"LowGQ,PASS": 3}
    recall = (out / "recall.tsv").read_text().splitlines()
    assert len(recall) == 2 and "20260301_B" in recall[1]
    samples = {l.split("\t")[0]: l for l in (out / "samples.tsv").read_text().splitlines()[1:]}
    assert "newest_run" in samples["26T00001"]
    assert "targeted_pgx_genes" in (out / "cases.tsv").read_text().splitlines()[0]
    assert "可重跑 PGx" in capsys.readouterr().out


def test_prefix_matches_group():
    assert inv.prefix_matches("26T00001", ("26T",))
    assert not inv.prefix_matches("26TC0001", ("26T",))
    assert inv.prefix_matches("26TC0001", ("26TC",))
    assert inv.prefix_matches("26T01086", ("26T01",))
    assert not inv.prefix_matches("26T02000", ("26T01",))


def test_prefix_option_excludes_longer_group(tmp_path):
    raw = tmp_path / "Novaseq"
    _case(raw / "20260101_A", "26T00001")
    _case(raw / "20260101_A", "26TC0002")
    out = tmp_path / "out"
    assert inv.main(["--root", str(raw), "--tertiary-root", str(tmp_path / "none"),
                     "--prefix", "26T", "--out", str(out)]) == 0
    summary = json.loads((out / "summary.json").read_text())
    assert summary["sample_ids"] == 1 and summary["by_prefix"] == {"26T": 1}


def test_version_from_command_line(tmp_path):
    g = tmp_path / "x.gvcf.gz"
    with gzip.open(g, "wt") as fh:
        fh.write('##fileformat=VCFv4.2\n'
                 '##DRAGENCommandLine=<ID=HashTableBuild,Version="SW: 01.003.044.3.6.5, HW: 01.003.044",Date="x">\n'
                 '##DRAGENCommandLine=<ID=dragen,Version="SW: 07.021.624.3.10.4, HW: 07.021.624",Date="y">\n'
                 '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n')
    assert inv.gvcf_header(g)["dragen_version"] == "SW: 07.021.624.3.10.4, HW: 07.021.624"
