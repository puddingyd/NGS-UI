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
