"""scripts/pgx_compare/batch_rerun_pgx.py

The end-to-end test runs real Nextflow on the stub pipeline used by
test_pgx_rerun_nextflow.py; set NGS_UI_TEST_NEXTFLOW to enable it.
"""
import csv
import json
import os
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts" / "pgx_compare"))
sys.path.insert(0, str(REPO / "tests"))
import batch_rerun_pgx as br  # noqa: E402
import test_pgx_rerun_nextflow as t1  # noqa: E402

# GATK stub: low-quality het at the CYP2C9 *33 site only for BAMs that say so.
FAKE_GATK = r'''#!/usr/bin/env python3
import gzip, sys
a = sys.argv
out = a[a.index("-O") + 1]
mnp = a[a.index("--max-mnp-distance") + 1]
bam = open(a[a.index("-I") + 1]).read()
if "fail" in bam:
    sys.exit(3)
rows = [("chr19", 15879621, "C", "T", "0/1:3,6:9:99", "inf", ".")]
if "lowgq" in bam:
    rows.append(("chr10", 94942255, "G", "A", "0/1:13,1:14:3", "5.2", "LowQual"))
if mnp != "0":
    rows.append(("chr10", 94842865, "CA", "TG", "0/1:6,6:12:50", "80", "."))
with gzip.open(out, "wt") as fh:
    fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n")
    for c, p, r, x, s, q, f in sorted(rows):
        fh.write(f"{c}\t{p}\t.\t{r}\t{x}\t{q}\t{f}\tDP=10\tGT:AD:DP:GQ\t{s}\n")
'''


def _batch_tree(tmp_path, extra=()):
    code, env, ui, run = t1._tree(tmp_path)
    t1._exe(tmp_path / "bin" / "gatk", FAKE_GATK)
    (run / "bam" / f"{t1.SID}.bam").write_text("lowgq")
    others = {"26T00002": "clean", **dict(extra)}
    for sid, content in others.items():
        (run / "bam" / f"{sid}.bam").write_text(content)
        (run / "bam" / f"{sid}.bam.bai").write_text("bai")
        (run / "vcf.gz" / f"{sid}.hard-filtered.vcf.gz").write_text("vcf")
        (run / "vcf.gz" / f"{sid}.hard-filtered.vcf.gz.tbi").write_text("tbi")
        germ = run / "other" / sid / "germline_seq"
        germ.mkdir(parents=True)
        (germ / f"{sid}.targeted.json").write_text(json.dumps({"locusAnnotations": [
            {"gene": "CYP2C9", "genotype": "*1/*1"}, {"gene": "CYP4F2", "genotype": "*1/*3"}]}))
    recall = tmp_path / "recall.tsv"
    with open(recall, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["sample", "run", "bam", "bai", "vcf", "vcf_index", "targeted", "gvcf"])
        for sid in (t1.SID, *others):
            g = run / "other" / sid / "germline_seq"
            w.writerow([sid, "run", run / "bam" / f"{sid}.bam", run / "bam" / f"{sid}.bam.bai",
                        run / "vcf.gz" / f"{sid}.hard-filtered.vcf.gz",
                        run / "vcf.gz" / f"{sid}.hard-filtered.vcf.gz.tbi", g / f"{sid}.targeted.json", ""])
    return code, env, ui, recall


def test_sample_rows_find_tertiary_outputs(tmp_path):
    code, env, ui, recall = _batch_tree(tmp_path)
    rows = {r["sample"]: r for r in br.sample_rows(br.read_recall(recall), tmp_path / "tertiary")}
    assert rows[t1.SID]["mito_tsv"].endswith(f"04_mito/{t1.SID}.mito.tsv")
    assert rows[t1.SID]["published"].endswith("07_pgx")
    assert rows["26T00002"]["mito_tsv"] == "" and rows["26T00002"]["published"] == ""


def test_dry_run_writes_patched_code(tmp_path):
    code, env, ui, recall = _batch_tree(tmp_path)
    out = tmp_path / "out"
    assert br.main(["--recall", str(recall), "--out", str(out), "--code-dir", str(code), "--profile", "dgm",
                    "--env-script", str(env), "--tertiary-root", str(tmp_path / "tertiary"), "--dry-run"]) == 0
    flt = (out / "code" / "m0_flt" / "modules" / "pgx_annotation.nf").read_text()
    assert "-v use_filter=1" in flt and "--max-mnp-distance 0 " in flt
    assert "errorStrategy" in (out / "pgx_compare.config").read_text()
    assert not (out / "chunks").exists()
    br.main(["--recall", str(recall), "--out", str(out), "--code-dir", str(code), "--profile", "dgm",
             "--env-script", str(env), "--tertiary-root", str(tmp_path / "tertiary"), "--dry-run",
             "--resource", "PGX_OPTITYPE:cpus=4,memory=16GB"])
    assert "withName: 'PGX_OPTITYPE'" in (out / "pgx_compare.config").read_text()


def test_reuse_optitype(tmp_path):
    code, env, ui, recall = _batch_tree(tmp_path)
    out = tmp_path / "out"
    assert br.main(["--recall", str(recall), "--out", str(out), "--code-dir", str(code), "--profile", "dgm",
                    "--env-script", str(env), "--tertiary-root", str(tmp_path / "tertiary"), "--dry-run",
                    "--reuse-optitype"]) == 0
    staged = sorted(p.name for p in (out / "reuse" / "optitype").iterdir())
    assert staged == [f"{t1.SID}.optitype.tsv"]
    mod = (out / "code" / "m0" / "modules" / "pgx_annotation.nf").read_text()
    block = mod[mod.index("process PGX_OPTITYPE {"):mod.index("process PGX_PHARMCAT {")]
    assert f"{out}/reuse/optitype/${{sample_id}}.optitype.tsv" in block
    assert block.index("exit 0") < block.index("printf")
    with pytest.raises(br.rr.PatchError):
        br.reuse_optitype("process X {\n}\n", out)


@pytest.mark.skipif(not os.environ.get("NGS_UI_TEST_NEXTFLOW"), reason="set NGS_UI_TEST_NEXTFLOW")
def test_end_to_end(tmp_path, capsys):
    code, env, ui, recall = _batch_tree(tmp_path)
    out = tmp_path / "out"
    argv = ["--recall", str(recall), "--out", str(out), "--code-dir", str(code), "--profile", "dgm",
            "--env-script", str(env), "--nextflow", os.environ["NGS_UI_TEST_NEXTFLOW"],
            "--tertiary-root", str(tmp_path / "tertiary"), "--chunk-size", "1"]
    rc = br.main(argv)
    text = capsys.readouterr().out
    assert rc == 0, text
    for i in (0, 1):
        done = json.loads((out / "chunks" / f"{i:04d}" / "done.json").read_text())
        assert all(v["exit"] == 0 for v in done["variants"].values())
        assert not (out / "chunks" / f"{i:04d}" / "work").exists()
    # StellarPGx ran once per sample and was reused by the later variants.
    log = (out / "chunks" / "0000" / "logs" / "m0_gq20.log").read_text()
    assert "Cached process > PGX_ANNOTATE:PGX_STELLARPGX" in log

    summary = {(r["column"], r["gene"]): r for r in
               csv.DictReader(open(out / "report" / "summary.tsv"), delimiter="\t")}
    assert summary[("prod", "CYP2C9")]["equal"] == "1" and summary[("prod", "CYP2C9")]["diff"] == "1"
    for v in ("m0_flt", "m0_gq20"):
        assert summary[(v, "CYP2C9")]["equal"] == "2" and summary[(v, "CYP2C9")]["diff"] == "0"
        assert summary[(v, "CYP4F2")]["equal"] == "2"
    assert summary[("published", "CYP2C9")]["compared"] == "1"
    trans = {(r["base"], r["variant"], r["gene"]): r for r in
             csv.DictReader(open(out / "report" / "transitions.tsv"), delimiter="\t")}
    assert trans[("prod", "m0_flt", "CYP2C9")]["fixed"] == "1"
    assert trans[("prod", "m0_flt", "ALL")]["broken"] == "0"
    changes = list(csv.DictReader(open(out / "report" / "filter_changes.tsv"), delimiter="\t"))
    assert {(c["variant"], c["sample"], c["POS"]) for c in changes} == {
        ("m0_flt", t1.SID, "94942255"), ("m0_gq20", t1.SID, "94942255")}
    assert "相對 prod" in text and "fixed" in text
    # Per-task timing is traced; cached tasks are not counted again.
    assert (out / "chunks" / "0000" / "logs" / "prod.trace.1.txt").is_file()
    times = {r["process"]: r for r in
             csv.DictReader(open(out / "report" / "process_time.tsv"), delimiter="\t")}
    assert times["PGX_STELLARPGX"]["tasks"] == "2"
    assert "各 process 實際執行時間" in text

    # Running again does nothing new and only rebuilds the report.
    assert br.main(argv) == 0
    assert "已完成 2 批" in capsys.readouterr().out


@pytest.mark.skipif(not os.environ.get("NGS_UI_TEST_NEXTFLOW"), reason="set NGS_UI_TEST_NEXTFLOW")
def test_failed_sample_is_skipped(tmp_path, capsys):
    code, env, ui, recall = _batch_tree(tmp_path, extra={"26T00003": "fail"})
    out = tmp_path / "out"
    rc = br.main(["--recall", str(recall), "--out", str(out), "--code-dir", str(code), "--profile", "dgm",
                  "--env-script", str(env), "--nextflow", os.environ["NGS_UI_TEST_NEXTFLOW"],
                  "--tertiary-root", str(tmp_path / "tertiary"), "--variant", "prod:mnp=1",
                  "--variant", "m0_flt:mnp=0,flt=1"])
    text = capsys.readouterr().out
    assert rc == 0, text
    summary = {(r["column"], r["gene"]): r for r in
               csv.DictReader(open(out / "report" / "summary.tsv"), delimiter="\t")}
    assert summary[("m0_flt", "CYP2C9")]["equal"] == "2"
    assert summary[("m0_flt", "CYP2C9")]["no_result"] == "1"
    assert "1 例失敗，排除後重跑：26T00003（PGX_GVCF）" in text
    done = json.loads((out / "chunks" / "0000" / "done.json").read_text())
    assert done["failed"] == {"26T00003": "prod:PGX_GVCF"}
    assert "26T00003" not in (out / "chunks" / "0000" / "samplesheet.tsv").read_text()
    assert "26T00003" in (out / "report" / "failed_samples.tsv").read_text()


def test_publish_mtrn1_adds_publish_dir():
    text = ("process PGX_MTRN1 {\n    label 'x'\n    containerOptions \"o\"\n    input:\n"
            "    tuple val(sample_id), path(bam)\n}\n\nprocess PGX_PARSE {\n    containerOptions \"o\"\n}\n")
    out = br.publish_mtrn1(text)
    assert out.count("publishDir") == 1
    assert "pgx_mtrn1" in out.split("process PGX_PARSE")[0]
    assert br.publish_mtrn1("process OTHER {\n}\n") == "process OTHER {\n}\n"


def test_mtrn1_mpileup(tmp_path):
    vcf = tmp_path / "x.mtrn1.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
                   "chrM\t827\t.\tA\t.\t.\t.\tDP=40\tGT:DP\t0/0:40\n"
                   "chrM\t1555\t.\tA\tG\t200\t.\tDP=50\tGT:DP\t1/1:50\n")
    sites = br.mtrn1_mpileup(vcf)
    assert br.mtrn1_carrier(sites) is True
    text = br.mtrn1_text(sites)
    assert "m.1494C>T 無資料" in text and "m.1555A>G GT=1/1 DP=50" in text
    assert br.mtrn1_mpileup(tmp_path / "none.vcf") is None


def test_report_uses_platform_rules(tmp_path):
    """NAT2 legacy DRAGEN names (*13A -> *4) count as equal with the NGS-UI rules."""
    sid = "26T00001"
    out = tmp_path / "out"
    pdir = out / "results" / "prod" / sid / "07_pgx"
    pdir.mkdir(parents=True)
    (pdir / f"{sid}.pharmcat.report.json").write_text(json.dumps({"genes": {"NAT2": {
        "alleleDefinitionVersion": "2026-02-09-10-28", "alleleDefinitionSource": "CLINPGX",
        "sourceDiplotypes": [{"label": "*4/*6"}], "variants": []}}}))
    (pdir / f"{sid}.pgx.tsv").write_text("GENE\tDIPLOTYPE\n")
    targeted = tmp_path / "t.json"
    targeted.write_text(json.dumps({"locusAnnotations": [{
        "gene": "NAT2", "genotype": "*6/*13A; *6A/*4",
        "starAlleleDatabaseSource": "PharmGKB Database Version: Snapshot-2022.01.01"}]}))
    samples = [{"sample": sid, "targeted": str(targeted), "published": ""}]
    br.build_report(samples, [br.rr.parse_variant("prod:mnp=1")], out, ["prod"],
                    backend=str(Path(__file__).resolve().parents[1] / "backend"))
    rows = {r["gene"]: r for r in csv.DictReader(open(out / "report" / "per_gene.tsv"), delimiter="\t")}
    assert rows["NAT2"]["prod=D"] == "="


def test_resource_config():
    text = br.resource_config(["PGX_OPTITYPE:cpus=4,memory=16.GB,maxForks=6"])
    assert "withName: 'PGX_OPTITYPE'" in text
    assert "cpus = 4" in text and "memory = '16 GB'" in text and "maxForks = 6" in text
    assert br.resource_config(None) == ""
    for bad in ["optitype:cpus=4", "PGX_OPTITYPE:cpus=x", "PGX_OPTITYPE:time=1h", "PGX_OPTITYPE"]:
        with pytest.raises(SystemExit):
            br.resource_config([bad])


@pytest.mark.skipif(not os.environ.get("NGS_UI_TEST_NEXTFLOW"), reason="set NGS_UI_TEST_NEXTFLOW")
def test_end_to_end_reuse_optitype(tmp_path, capsys):
    code, env, ui, recall = _batch_tree(tmp_path)
    pub = ui / "07_pgx" / f"{t1.SID}.optitype.tsv"
    pub.write_text("GENE\tALLELE_1\tALLELE_2\tSOURCE\nHLA-A\t*02:07\t*24:02\tOptiType\n")
    out = tmp_path / "out"
    rc = br.main(["--recall", str(recall), "--out", str(out), "--code-dir", str(code), "--profile", "dgm",
                  "--env-script", str(env), "--nextflow", os.environ["NGS_UI_TEST_NEXTFLOW"],
                  "--tertiary-root", str(tmp_path / "tertiary"), "--variant", "m0:mnp=0", "--reuse-optitype"])
    assert rc == 0, capsys.readouterr().out
    got = out / "results" / "m0" / t1.SID / "07_pgx" / f"{t1.SID}.optitype.tsv"
    assert got.read_text() == pub.read_text()
    # A sample without a published result still runs OptiType.
    other = out / "results" / "m0" / "26T00002" / "07_pgx" / "26T00002.optitype.tsv"
    assert "*11:01" in other.read_text()


def test_skip_optitype_params():
    assert br.skip_optitype_params("    if (params.run_pgx_hla) {\n") == {"run_pgx_hla": False}
    with pytest.raises(br.rr.PatchError):
        br.skip_optitype_params("process PGX_OPTITYPE {\n}\n")
    with pytest.raises(SystemExit):
        br.main(["--recall", "x", "--out", "y", "--skip-optitype", "--reuse-optitype"])


@pytest.mark.skipif(not os.environ.get("NGS_UI_TEST_NEXTFLOW"), reason="set NGS_UI_TEST_NEXTFLOW")
def test_end_to_end_skip_optitype(tmp_path, capsys):
    code, env, ui, recall = _batch_tree(tmp_path)
    out = tmp_path / "out"
    rc = br.main(["--recall", str(recall), "--out", str(out), "--code-dir", str(code), "--profile", "dgm",
                  "--env-script", str(env), "--nextflow", os.environ["NGS_UI_TEST_NEXTFLOW"],
                  "--tertiary-root", str(tmp_path / "tertiary"), "--variant", "m0:mnp=0", "--skip-optitype"])
    assert rc == 0, capsys.readouterr().out
    for sid in (t1.SID, "26T00002"):
        pdir = out / "results" / "m0" / sid / "07_pgx"
        assert (pdir / f"{sid}.pharmcat.report.json").is_file()
        assert not (pdir / f"{sid}.optitype.tsv").exists()
    params = json.loads((out / "chunks" / "0000" / "params.m0.json").read_text())
    assert params["run_pgx_hla"] is False
