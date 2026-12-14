import gzip
import math

import pytest
from fastapi import HTTPException

from app.routers import igv
from app.services import igv_coverage


@pytest.fixture(autouse=True)
def _clear():
    igv_coverage.clear_cache()
    yield
    igv_coverage.clear_cache()


def _dragen(root):
    run = root / "20261130_RUN"
    (run / "bam").mkdir(parents=True)
    bam = run / "bam" / "26T01814.bam"
    bam.write_bytes(b"bam")
    gs = run / "other" / "26T01814" / "germline_seq"
    gs.mkdir(parents=True)
    for name in ("tn.bw", "seg.bw", "hard-filtered.baf.bw"):
        (gs / f"26T01814.{name}").write_bytes(b"bw")
    (run / "vcf.gz").mkdir()
    for name in ("26T01814.hard-filtered.vcf.gz", "26T01814.hard-filtered.vcf.gz.tbi"):
        (run / "vcf.gz" / name).write_bytes(b"vcf")
    (gs / "26T01814.seg.called").write_text(
        "Sample\tChromosome\tStart\tEnd\tNum_Targets\tSegment_Mean\tSegment_Call\n"
        "26T01814\tchr15\t20212550\t20421468\t76\t3.9473434923420787\t+\n"
        "26T01814\tchr15\t22707200\t23124083\t278\t0.52090794758619718\t-\n"
        "26T01814\tchr15\t26504180\t26507360\t3\t1.0127910907983632e-09\t-\n"
        "26T01814\tchr15\t28724310\t30078569\t1092\t0.99461525581878119\t0\n"
    )
    return bam


def _nckuh(root, sid="26WE0048"):
    sample = root / "WES_batch" / sid
    (sample / "02_alignment").mkdir(parents=True)
    bam = sample / "02_alignment" / f"{sid}.aligned.sorted.bam"
    bam.write_bytes(b"bam")
    cnv = sample / "05_cnv_sv"
    cnv.mkdir()
    (cnv / f"{sid}.denoisedCR.tsv").write_text(
        "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n"
        "CONTIG\tSTART\tEND\tLINEAR_COPY_RATIO\n"
        "chr1\t101\t200\t2.0\n"
        "chr1\t301\t400\t1.0\n"
        "chr2\t101\t200\t2.0\n"
        "chr3\t101\t200\t2.0\n"
        "chrX\t101\t200\t1.0\n"
    )
    qc = sample / "03_alignment_qc"
    qc.mkdir()
    with gzip.open(qc / f"{sid}.regions.bed.gz", "wt") as fh:
        fh.write("chr1\t100\t200\tCEX-chr1-101-200\t163.89\nchr1\t300\t400\tCEX-chr1-301-400\t80.5\n")
    return bam


def test_dragen_bigwigs_found_next_to_bam(tmp_path):
    bam = _dragen(tmp_path)
    tracks = igv_coverage.tracks_for_bam(bam)
    assert [t["kind"] for t in tracks] == ["dragen_tn", "dragen_seg", "vcf_baf"]
    assert [t["format"] for t in tracks] == ["bigwig", "data", "baf"]
    # BAF from the SNV VCF (not baf.bw, whose zoomed-out means blur the bands).
    assert tracks[2]["path"].endswith("vcf.gz/26T01814.hard-filtered.vcf.gz")
    assert tracks[0]["path"].endswith("other/26T01814/germline_seq/26T01814.tn.bw")
    # Segments come from seg.called (linear Segment_Mean), not seg.bw.
    assert tracks[1]["path"].endswith("26T01814.seg.called")


def test_dragen_segments_converted_to_log2(tmp_path):
    bam = _dragen(tmp_path)
    seg = bam.parent.parent / "other" / "26T01814" / "germline_seq" / "26T01814.seg.called"
    data = igv_coverage.chromosome_data(seg, "chr15")
    assert data["starts"] == [20212550, 22707200, 26504180, 28724310]
    v = data["values"]
    assert math.isclose(v[0], math.log2(3.9473434923420787), abs_tol=1e-4)
    assert math.isclose(v[1], -0.9409, abs_tol=1e-3)   # 0.52 → about −1 (one copy)
    assert v[2] == igv_coverage.LOG2_FLOOR             # ~0 copies floored
    assert math.isclose(v[3], 0.0, abs_tol=0.01)       # 1 → 0 (normal)


def test_nckuh_wes_tracks_and_gatk_log2_against_autosomal_median(tmp_path):
    bam = _nckuh(tmp_path)
    kinds = [t["kind"] for t in igv_coverage.tracks_for_bam(bam)]
    assert kinds == ["gatk_cr", "mosdepth"]
    cr = bam.parent.parent / "05_cnv_sv" / "26WE0048.denoisedCR.tsv"
    data = igv_coverage.chromosome_data(cr, "chr1")
    # Autosomal median 2.0 → normal 0, single copy -1; GATK 1-based → 0-based.
    assert data["starts"] == [100, 300] and data["ends"] == [200, 400]
    assert data["values"] == [0.0, -1.0]
    assert igv_coverage.chromosome_data(cr, "X")["values"] == [-1.0]
    assert igv_coverage.chromosome_data(cr, "chr9")["values"] == []
    depth = igv_coverage.chromosome_data(bam.parent.parent / "03_alignment_qc" / "26WE0048.regions.bed.gz", "chr1")
    assert depth["values"] == [163.89, 80.5]


def test_nckuh_wgs_cnvkit_uses_plain_segmentation(tmp_path):
    sample = tmp_path / "260629_WGS" / "26G00131"
    (sample / "02_alignment").mkdir(parents=True)
    bam = sample / "02_alignment" / "26G00131.aligned.sorted.bam"
    bam.write_bytes(b"bam")
    cnv = sample / "05_cnv_sv"
    cnv.mkdir()
    (cnv / "26G00131.aligned.sorted.cnr").write_text(
        "chromosome\tstart\tend\tgene\tdepth\tlog2\tweight\n"
        "chr1\t10000\t14941\t-\t13.8\t1.51799\t0.96\n"
        "chr1\t14941\t19883\t-\t9.1\t0.927047\t0.96\n"
        "chr2\t10000\t14941\t-\t9.1\t-0.5\t0.96\n"
    )
    (cnv / "26G00131.aligned.sorted.cns").write_text(
        "chromosome\tstart\tend\tgene\tlog2\tdepth\tprobes\tweight\tci_lo\tci_hi\n"
        "chr1\t10000\t138482\t-\t0.79855\t9.5\t26\t25\t0.77\t0.86\n"
    )
    for name in ("26G00131.call.cns", "26G00131.aligned.sorted.call.cns"):
        (cnv / name).write_text("chromosome\tstart\tend\tgene\tlog2\tcn\nchr1\t1\t2\t-\t0.8\t4\n")
    tracks = igv_coverage.tracks_for_bam(bam)
    assert [t["kind"] for t in tracks] == ["cnvkit_cnr", "cnvkit_cns"]
    assert tracks[1]["path"].endswith("26G00131.aligned.sorted.cns")
    cnr = igv_coverage.chromosome_data(cnv / "26G00131.aligned.sorted.cnr", "chr1", 12000, 30000)
    assert cnr["starts"] == [10000, 14941] and cnr["values"] == [1.518, 0.927]
    seg = igv_coverage.chromosome_data(cnv / "26G00131.aligned.sorted.cns", "1")
    assert seg["chr"] == "chr1" and math.isclose(seg["values"][0], 0.7986, abs_tol=1e-4)


def test_downsample_keeps_range_and_cache_refreshes_on_change(tmp_path, monkeypatch):
    path = tmp_path / "s.aligned.sorted.cnr"
    rows = "".join(f"chr1\t{i * 10}\t{i * 10 + 10}\t-\t1\t{i % 2}\t1\n" for i in range(1000))
    path.write_text("chromosome\tstart\tend\tgene\tdepth\tlog2\tweight\n" + rows)
    monkeypatch.setattr(igv_coverage, "MAX_FEATURES", 100)
    data = igv_coverage.chromosome_data(path, "chr1")
    assert data["downsampled"] and len(data["starts"]) == 100
    assert data["starts"][0] == 0 and data["ends"][-1] == 10000
    assert all(math.isclose(v, 0.5) for v in data["values"])
    path.write_text("chromosome\tstart\tend\tgene\tdepth\tlog2\tweight\nchr1\t0\t10\t-\t1\t2.0\t1\n")
    import os
    os.utime(path, ns=(1, 1))
    assert igv_coverage.chromosome_data(path, "chr1")["values"] == [2.0]


def test_router_limits_paths_and_kinds(tmp_path, monkeypatch):
    root = tmp_path / "root"
    outside = tmp_path / "outside"
    bam = _nckuh(root)
    other = _nckuh(outside, "X1")
    monkeypatch.setattr(igv, "_ALL_BAM_ROOTS", (root.resolve(),))
    res = igv.list_cnv_tracks(bam=[str(bam), str(other), str(bam) + ".bai"])
    assert [len(s["tracks"]) for s in res["samples"]] == [2, 0, 0]
    cr = bam.parent.parent / "05_cnv_sv" / "26WE0048.denoisedCR.tsv"
    assert igv.cnv_data(path=str(cr), chr="chr1", start=None, end=None)["values"] == [0.0, -1.0]
    with pytest.raises(HTTPException) as e:
        igv.cnv_data(path=str(other.parent.parent / "05_cnv_sv" / "X1.denoisedCR.tsv"), chr="chr1", start=None, end=None)
    assert e.value.status_code == 403
    with pytest.raises(HTTPException) as e:
        igv.cnv_data(path=str(bam), chr="chr1", start=None, end=None)
    assert e.value.status_code == 400
    with pytest.raises(HTTPException) as e:
        igv.cnv_data(path=str(cr), chr="chr1;rm", start=None, end=None)
    assert e.value.status_code == 400
    assert ".bw" in igv._ALLOWED_SUFFIXES


def test_baf_folded_and_het_fraction_from_vcf(tmp_path, monkeypatch):
    vcf = tmp_path / "S.ensemble.fixed.vcf.gz"
    vcf.write_bytes(b"vcf")
    # pos, DV AD, HC AD: the deeper sample column wins; DP < 10 dropped.
    lines = []
    for i in range(40):  # normal: alternating het / hom-alt
        ad = "15,15" if i % 2 == 0 else "0,30"
        lines.append(f"{1_000_000 + i * 100_000}\t.\t{ad}")
    for i in range(40):  # deletion: only hom-like (all ALT or all REF-ish)
        lines.append(f"{10_000_000 + i * 100_000}\t3,27\t.")
    lines.append("20000000\t2,3\t.")  # too shallow
    calls = []

    def fake_query(path, chrom):
        calls.append(chrom)
        return lines
    monkeypatch.setattr(igv_coverage, "_query_vcf", fake_query)
    data = igv_coverage.baf_data(vcf, "chr15")
    assert data["sites"] == 80
    pts = data["points"]["values"]
    assert pts[0] == 0.5 and pts[1] == 1.0 and pts[40] == 0.9
    assert data["points"]["starts"][0] == 999_999
    het = data["het"]
    assert het["run"] == 10
    assert het["values"][:4] == [0.5, 0.5, 0.5, 0.5]
    assert het["values"][4:] == [0.0, 0.0, 0.0, 0.0]
    assert het["starts"][4] == 9_999_999 and het["ends"][4] == 10_900_000
    # Dense data (WGS: hundreds of sites per Mb) uses runs of 50 sites.
    monkeypatch.setattr(igv_coverage, "_query_vcf", lambda p, c: [f"{1000 + i}\t10,10" for i in range(200)])
    assert igv_coverage.baf_data(vcf, "chr2")["het"]["run"] == 50
    igv_coverage.baf_data(vcf, "15")  # same chromosome key → cached
    assert calls == ["chr15"]


def test_nckuh_baf_vcf_needs_index(tmp_path):
    bam = _nckuh(tmp_path)
    snv = bam.parent.parent / "04_snv_indel"
    snv.mkdir()
    vcf = snv / "26WE0048.ensemble.fixed.vcf.gz"
    vcf.write_bytes(b"vcf")
    assert "vcf_baf" not in [t["kind"] for t in igv_coverage.tracks_for_bam(bam)]
    (snv / "26WE0048.ensemble.fixed.vcf.gz.tbi").write_bytes(b"tbi")
    tracks = igv_coverage.tracks_for_bam(bam)
    assert [t["kind"] for t in tracks] == ["gatk_cr", "mosdepth", "vcf_baf"]


def test_baf_router_checks_path_and_name(tmp_path, monkeypatch):
    root = tmp_path / "root"
    bam = _nckuh(root)
    monkeypatch.setattr(igv, "_ALL_BAM_ROOTS", (root.resolve(),))
    monkeypatch.setattr(igv_coverage, "_query_vcf", lambda p, c: ["100\t5,5"])
    cr = bam.parent.parent / "05_cnv_sv" / "26WE0048.denoisedCR.tsv"
    with pytest.raises(HTTPException) as e:
        igv.baf_data(path=str(cr), chr="chr1")
    assert e.value.status_code == 400
    vcf = bam.parent.parent / "26WE0048.ensemble.fixed.vcf.gz"
    vcf.write_bytes(b"vcf")
    assert igv.baf_data(path=str(vcf), chr="chr1")["points"]["values"] == [0.5]
    outside = tmp_path / "o.ensemble.fixed.vcf.gz"
    outside.write_bytes(b"vcf")
    with pytest.raises(HTTPException) as e:
        igv.baf_data(path=str(outside), chr="chr1")
    assert e.value.status_code == 403
