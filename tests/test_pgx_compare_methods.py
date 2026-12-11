import importlib.util
from pathlib import Path

spec = importlib.util.spec_from_file_location(
    "compare_pgx_methods", Path(__file__).resolve().parents[1] / "scripts/pgx_compare/compare_pgx_methods.py")
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)

HEAD = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"


def records(path):
    return [l.rstrip("\n").split("\t") for l in open(path) if not l.startswith("#")]


def test_quality_rule_sets_low_quality_nonref_to_ref_or_nocall(tmp_path):
    src = tmp_path / "hc.vcf"
    src.write_text(HEAD +
        "chr10\t100\t.\tG\tA\t12\t.\tDP=5\tGT:AD:DP:GQ:PL\t0/1:3,2:5:12:12,0,80\n"
        "chr10\t200\t.\tC\tT\tinf\t.\t.\tGT:AD:DP:GQ:PL\t0/1:15,14:29:99:99,0,99\n"
        "chr10\t300\t.\tA\tG\t30\t.\t.\tGT:AD:DP:GQ:PL\t0/0:30,0:30:90:0,90,900\n")
    changed = m.transform_vcf(src, tmp_path / "a.vcf", mode="ref", rule="quality", min_gq=20, min_dp=10)
    assert [(c["pos"], c["new_gt"]) for c in changed] == [(100, "0/0")]
    recs = records(tmp_path / "a.vcf")
    assert recs[0][9].startswith("0/0:3,2:5:12") and recs[1][5] == "99" and recs[1][9].startswith("0/1")
    m.transform_vcf(src, tmp_path / "b.vcf", mode="nocall", rule="quality", min_gq=20, min_dp=10)
    assert records(tmp_path / "b.vcf")[0][9].startswith("./.")
    assert m.transform_vcf(src, tmp_path / "c.vcf", mode="ref", rule="none") == []
    assert records(tmp_path / "c.vcf")[0][9].startswith("0/1")


def test_filter_rule_follows_dragen_filter_and_trims_non_ref_alleles(tmp_path):
    src = tmp_path / "g.vcf"
    src.write_text(HEAD +
        "chr10\t100\t.\tG\tA,<NON_REF>\t3\tLowGQ\t.\tGT:AD:DP:GQ\t0/1:3,2,0:5:3\n"
        "chr10\t200\t.\tC\tT,<NON_REF>\t50\tPASS\t.\tGT:AD:DP:GQ\t0/1:15,14,0:29:50\n"
        "chr10\t300\t.\tA\t<NON_REF>\t.\tLowGQ\tEND=300\tGT:DP:GQ\t0/0:2:0\n"
        "chrX\t400\t.\tT\tC,<NON_REF>\t40\tPASS\t.\tGT:GQ\t1:40\n")
    changed = m.transform_vcf(src, tmp_path / "b.vcf", mode="ref", rule="filter", trim=True)
    assert [(c["pos"], c["filter"]) for c in changed] == [(100, "LowGQ")]
    recs = records(tmp_path / "b.vcf")
    assert [(r[4], r[8], r[9]) for r in recs] == [(".", "GT", "0/0"), ("T", "GT", "0/1"),
                                                  (".", "GT", "0/0"), ("C", "GT", "1")]
    m.transform_vcf(src, tmp_path / "n.vcf", mode="nocall", rule="filter", trim=True)
    assert records(tmp_path / "n.vcf")[0][9] == "./."


def test_dragen_and_pharmcat_parsing(tmp_path):
    import json
    rep = tmp_path / "r.json"
    rep.write_text(json.dumps({"genes": {"CYP2C9": {"sourceDiplotypes": [{"label": "*1/*33"}], "variants": [
        {"chromosome": "chr10", "position": 1, "call": "G/A", "referenceAllele": "G", "dbSnpId": "rs1"},
        {"chromosome": "chr10", "position": 2, "call": "C/C", "referenceAllele": "C"}]}}}))
    got = m.pharmcat_genes(rep)["CYP2C9"]
    assert got["labels"] == ["*1/*33"] and got["calls"] == ["chr10:1 rs1 G/A"]
    tj = tmp_path / "t.json"
    tj.write_text(json.dumps({"locusAnnotations": [{"gene": "CYP2C9", "genotype": "*1/*1;*1/*2",
                                                     "missingVariantSites": [{"id": "x:LowGQ"}]}]}))
    d = m.dragen_genes(tj)["CYP2C9"]
    assert d["labels"] == ["*1/*1", "*1/*2"] and d["calls"] == ["x:LowGQ"]
    canon = m._fallback_canonical
    assert m.same(canon, "CYP2C9", ["*1/*33"], d["labels"]) is False
    assert m.same(canon, "CYP2C9", ["*2/*1"], d["labels"]) is True
    assert m.same(canon, "CYP2C9", ["Reference/Reference"], ["*1/*1"]) is True
    assert m.same(canon, "CYP2C9", [], ["*1/*1"]) is None


def test_trim_drops_gvcf_header_and_info_so_pharmcat_accepts_it(tmp_path):
    src = tmp_path / "g.vcf"
    src.write_text("##fileformat=VCFv4.2\n##GVCFBlock0-1=minGQ=0(inclusive),maxGQ=1(exclusive)\n"
                   "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
                   "chr10\t300\t.\tA\t<NON_REF>\t.\tPASS\tEND=300;DP=2\tGT:DP:GQ\t0/0:2:0\n")
    m.transform_vcf(src, tmp_path / "b.vcf", mode="ref", rule="filter", trim=True)
    text = (tmp_path / "b.vcf").read_text()
    assert "GVCFBlock" not in text and records(tmp_path / "b.vcf")[0][7] == "."
    # PharmCAT 3.2.0 _check_for_gvcf: header GVCFBlock, or ALT <NON_REF>/<*>/. with END block > 1
    assert "END=" not in text


def test_vaf_and_mnp_records(tmp_path):
    assert m._vaf("30,6") == "0.17" and m._vaf(".") == "." and m._vaf("0,0") == "."
    src = tmp_path / "hc.vcf"
    src.write_text(HEAD +
        "chr10\t94781858\t.\tCG\tTA\t50\t.\t.\tGT:AD\t0/1:20,18\n"
        "chr10\t94781900\t.\tC\tT\t50\t.\t.\tGT:AD\t0/1:20,18\n"
        "chr10\t94781950\t.\tCA\tC\t50\t.\t.\tGT:AD\t0/1:20,18\n")
    assert m.mnp_records(src) == ["chr10:94781858 CG>TA GT=0/1 AD=20,18"]
    changed = m.transform_vcf(src, tmp_path / "a.vcf", mode="ref", rule="quality", min_gq=20, min_dp=10)
    assert changed[0]["vaf"] == "0.47"
