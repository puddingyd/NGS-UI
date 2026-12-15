"""Synthetic checks for scripts/cnv_recurrence/survey.py (read-only CNV survey)."""
from __future__ import annotations

import importlib.util
import json
import os
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("cnv_survey", REPO / "scripts/cnv_recurrence/survey.py")
survey = importlib.util.module_from_spec(spec)
sys.modules["cnv_survey"] = survey
spec.loader.exec_module(survey)

HEADER = ["AnnotSV_ID", "SV_chrom", "SV_start", "SV_end", "SV_length", "SV_type", "Samples_ID",
          "QUAL", "FILTER", "FORMAT", "SAMPLE", "Annotation_mode", "Gene_name", "ACMG_class",
          "P_loss_source", "P_gain_source", "B_loss_AFmax", "B_gain_AFmax"]
SINCE = "2026-11-30T14:00"


def _ts(text):
    return survey._parse_since(text)


def make_case(root: Path, sid: str, events, *, mrn="", batch="261201_WES", when="2026-12-05T10:00",
              status=None, edits=None, pipeline="nckuh", with_bam=True, gcnv_when=None,
              tertiary_when=None):
    """events: (chrom, start, end, type, cn, extra dict) – start/end 1-based like AnnotSV."""
    src = sid.rsplit("-", 1)[0]
    sample = root / sid
    post = sample / "08_postprocessing"
    post.mkdir(parents=True)
    second = root.parent / "nextflow_output" / batch / src
    vcf = second / "04_snv_indel" / f"{src}.ensemble.fixed.vcf.gz"
    vcf.parent.mkdir(parents=True)
    vcf.write_text("")
    stamp = _ts(when)
    if with_bam:
        bam = second / "02_alignment" / f"{src}.aligned.sorted.bam"
        bam.parent.mkdir(parents=True)
        bam.write_text("")
        os.utime(bam, (stamp, stamp))
    gcnv = second / "05_cnv_sv" / f"{src}.gcnv.vcf.gz"
    gcnv.parent.mkdir(parents=True)
    gcnv.write_text("")
    gstamp = _ts(gcnv_when) if gcnv_when else stamp
    os.utime(gcnv, (gstamp, gstamp))
    (post / f"{sid}.pipeline_source.json").write_text(json.dumps({
        "source_sample_id": src, "source_vcf_path": str(vcf), "pipeline_type": pipeline, "seq_type": "WES"}))
    (post / f"{sid}.sample_metadata.json").write_text(json.dumps({
        "mrn": mrn, "status": status or {}, "edits": edits or {}}))
    rows = ["\t".join(HEADER)]
    for i, (chrom, start, end, sv_type, cn, extra) in enumerate(events):
        aid = f"{chrom}_{start}_{end}_{sv_type}_{i}"
        gt = "1/1" if cn == 0 else "0/1"
        full = {"AnnotSV_ID": aid, "SV_chrom": chrom, "SV_start": start, "SV_end": end,
                "SV_type": sv_type, "QUAL": "50", "FILTER": "PASS", "FORMAT": "GT:CN",
                "SAMPLE": f"{gt}:{cn}", "Annotation_mode": "full", "Gene_name": extra.get("genes", "G1"),
                "ACMG_class": extra.get("acmg", "3"), "P_loss_source": extra.get("p_loss", ""),
                "P_gain_source": "", "B_loss_AFmax": extra.get("b_loss", ""), "B_gain_AFmax": ""}
        rows.append("\t".join(str(full.get(h, "")) for h in HEADER))
        split = dict(full, Annotation_mode="split")
        rows.append("\t".join(str(split.get(h, "")) for h in HEADER))
    cnv = sample / "06_cnv_sv" / f"{src}.cnv.annotated.tsv"
    cnv.parent.mkdir(parents=True)
    cnv.write_text("\n".join(rows) + "\n")
    if tertiary_when:
        os.utime(cnv, (_ts(tertiary_when), _ts(tertiary_when)))
    return sample


@pytest.fixture()
def targets(tmp_path):
    # 20 targets on chr1 every 1 kb (1000-1100, 2000-2100, …) and 10 on chr2
    lines = [f"chr1\t{k * 1000}\t{k * 1000 + 100}" for k in range(1, 21)]
    lines += [f"chr2\t{k * 1000}\t{k * 1000 + 100}" for k in range(1, 11)]
    bed = tmp_path / "targets.bed"
    bed.write_text("\n".join(lines) + "\n")
    return survey.load_targets(bed)


def test_reciprocal_examples():
    # Example 1 of the plan: exons 3–8 vs 5–10 → 4/6 both ways
    assert survey.reciprocal((3, 8), [(5, 10)], closed=True) == pytest.approx(4 / 6)
    # Example 2: exons 3–4 vs 3–20 → 2/18 on the bigger side
    assert survey.reciprocal((3, 4), [(3, 20)], closed=True) == pytest.approx(2 / 18)
    # Broken event: other patient's two pieces are joined first
    assert survey.reciprocal((1, 10), [(1, 5), (6, 10)], closed=True) == pytest.approx(1.0)


def test_captured_bp_weights_exon_size(tmp_path):
    # exon sizes 100, 100, 1000, 100 bp: A = exons 1–3, B = exons 2–4
    bed = tmp_path / "t.bed"
    bed.write_text("chr1\t1000\t1100\nchr1\t2000\t2100\nchr1\t3000\t4000\nchr1\t5000\t5100\n")
    t = survey.load_targets(bed)
    assert t.captured_bp("chr1", 900, 4500) == 1200
    assert t.captured_bp("chr1", 1050, 3500) == 50 + 100 + 500   # partial targets at both ends
    a, b = (900, 4500), (1900, 5500)
    assert survey.reciprocal((0, 2), [(1, 3)], closed=True) == pytest.approx(2 / 3)       # by exon count
    assert survey.captured_reciprocal(t, "chr1", a, [b]) == pytest.approx(1100 / 1200)    # by captured bp
    assert survey.captured_reciprocal(t, "chr1", (4100, 4900), [b]) is None              # no captured base
    # "inside": share of the query's captured bp covered by the other event
    assert survey.captured_inside(t, "chr1", (1000, 1100), [a]) == 1.0
    assert survey.captured_inside(t, "chr1", a, [(1000, 1100)]) == pytest.approx(100 / 1200)
    assert survey.bp_inside((1000, 1100), [(900, 1050), (1040, 1200)]) == 1.0


def test_interval_list_is_one_based(tmp_path):
    path = tmp_path / "x.interval_list"
    path.write_text("@HD\tVN:1.6\nchr1\t1001\t1100\t+\t.\n")
    t = survey.load_targets(path)
    assert t.starts["chr1"] == [1000] and t.ends["chr1"] == [1100]
    assert t.index_range("chr1", 1099, 1200) == (0, 0)
    assert t.index_range("chr1", 1100, 1200) is None


def test_survey_end_to_end(tmp_path, targets):
    root = tmp_path / "tertiary_output"
    root.mkdir()
    common = ("chr1", 3001, 8100, "DEL", 1, {"genes": "UGT2B17", "b_loss": "0.3"})
    # 4 patients share the common deletion (one of them as two broken pieces), one more has it twice (replicate)
    make_case(root, "26WE0001-nckuh", [common], mrn="A")
    make_case(root, "26WE0002-nckuh", [("chr1", 5001, 10100, "DEL", 1, {})], mrn="B")
    make_case(root, "26WE0003-nckuh", [("chr1", 3001, 5100, "DEL", 1, {}),
                                       ("chr1", 6001, 8100, "DEL", 0, {})], mrn="C")
    make_case(root, "26WE0004-nckuh", [common], mrn="D", batch="261210_WES",
              status={"chr1_3001_8100_DEL_0": "1"})
    make_case(root, "26WE0004_2-nckuh", [common], mrn="D", when="2026-12-01T10:00")
    # a small deletion inside the big one: not the same event (2 of 18 targets)
    make_case(root, "26WE0005-nckuh", [("chr1", 3001, 4100, "DEL", 1, {"acmg": "5", "p_loss": "ClinGen"})],
              mrn="E", edits={"chr1_3001_4100_DEL_0": {"ACMG_class_sv": "5"}})
    make_case(root, "26WE0006-nckuh", [("chr2", 2001, 3100, "DUP", 3, {})], mrn="F")
    # excluded: before the cut-off, DRAGEN, test sample, WGS id, no BAM but recent gCNV
    make_case(root, "26WE0007-nckuh", [common], mrn="G", when="2026-11-20T10:00")
    make_case(root, "26WE0008-dragen", [common], mrn="H", pipeline="dragen")
    make_case(root, "26WE0009T-nckuh", [common], mrn="I")
    make_case(root, "25G00001-nckuh", [common], mrn="J")
    make_case(root, "26WE0010-nckuh", [], mrn="K", with_bam=False)
    make_case(root, "26WE0011-nckuh", [common], mrn="L", gcnv_when="2026-11-08T10:00")
    make_case(root, "26WE0012-nckuh", [common], mrn="M", tertiary_when="2026-12-01T10:00")

    res = survey.analyse(root, since=_ts(SINCE), targets=targets, roster=None)
    reasons = {c.sample_id: c.reason for c in res["cases"]}
    assert reasons["26WE0007-nckuh"].startswith("二級分析早於")
    assert reasons["26WE0008-dragen"].startswith("DRAGEN")
    assert reasons["26WE0009T-nckuh"].startswith("測試檢體")
    assert reasons["25G00001-nckuh"].startswith("檢體編號")
    assert reasons["26WE0011-nckuh"].startswith("gCNV 早於 BAM")
    assert reasons["26WE0012-nckuh"].startswith("三級 CNV 註解早於")
    assert reasons["26WE0010-nckuh"] == "納入"            # gCNV date used, 0 events still in the denominator
    # patients A–F and K; D represented once by its latest sample
    assert len(res["reps"]) == 7 and res["denominator"] == 6
    assert "26WE0004-nckuh" in {c.sample_id for c in res["reps"]}

    evaluated = {e.case.sample_id + ":" + e.id: (e, m) for e, m in res["primary_evaluated"]}
    # patient C's two pieces were merged (gap < 250 kb) into one event for the query
    merged_c = [k for k in evaluated if k.startswith("26WE0003-nckuh:MERGED-CNV-chr1-3001-8100-DEL")]
    assert merged_c
    event, matches = evaluated["26WE0001-nckuh:chr1_3001_8100_DEL_0"]
    found = survey.carriers(matches, "target", 0.5)
    # B (exons 5–10 vs 3–8: 4/6), C (two pieces joined), D → 3; E's small deletion is not the same event
    assert found == {"mrn:B", "mrn:C", "mrn:D"}
    assert "mrn:E" in matches            # but it does overlap ("any overlap" count)
    assert len(survey.carriers(matches, "target", 0.8)) == 2   # B drops out at 80%

    out = tmp_path / "out"
    summary = survey.write_outputs(out, res, since_text=SINCE, targets=targets)
    assert summary["included_cases"] == 8 and summary["patients"] == 7
    assert summary["threshold_usable"] is False
    assert summary["primary_rule"] == "capin_70_merged"
    # at 50% A, B, C, D each carry it with 3 others (3/6 ≥ 2%); at 70% B (4/6 of captured bp) drops out
    assert summary["rules"]["capbp_50_merged"]["common"] == 4
    assert summary["rules"]["capbp_70_merged"]["common"] == 0
    # E's small deletion lies entirely inside A's, C's and D's deletion: "inside" makes it common
    assert summary["rules"]["capin_70_merged"]["common"] == 1
    hot = (out / "hotspots.tsv").read_text().splitlines()[1:]
    assert len(hot) == 1 and hot[0].split("\t")[1:3] == ["3001", "4100"]
    gap_n, gap_rows = res["threshold_gap"]
    assert gap_n == 4 and len(gap_rows) == 1 and "UGT2B17" in gap_rows[0]["genes"]
    in_n, in_rows = res["inside_only"]
    assert in_n == 1 and in_rows[0]["event"] == "chr1:3001-4100" and in_rows[0]["loose"] == 3
    marked = (out / "marked.tsv").read_text().splitlines()
    assert len(marked) == 3              # D's status 1, plus E's reviewer P (and its own status none)
    assert summary["marked"]["common_primary"] == 1
    report = (out / "report.md").read_text()
    assert "UGT2B17" in report and "26WE" not in report       # aggregates carry no sample IDs
    assert "26WE0001-nckuh" in (out / "inventory.tsv").read_text()


def test_reagent_group():
    old = ["23W00106-nckuh", "23WE0050-nckuh", "24W00012", "24WE0189-nckuh", "25W00003", "25WE0196",
           "26WE0001-nckuh", "26WE0146-nckuh", "26WE0146_2-nckuh"]
    new = ["26WE0147-nckuh", "26WE0248-nckuh", "26W00001-nckuh", "26W00150", "27WE0001-nckuh", "27W00002"]
    assert {survey.reagent_group(s) for s in old} == {"old"}
    assert {survey.reagent_group(s) for s in new} == {"new"}
    assert survey.reagent_group("26T00970-dragen") == "" and survey.reagent_group("25G00002") == ""


def test_groups_are_counted_separately(tmp_path, targets):
    root = tmp_path / "tertiary_output"
    root.mkdir()
    shared = ("chr1", 3001, 8100, "DEL", 1, {})
    artifact = ("chr2", 2001, 2100, "DEL", 0, {"genes": "MDM2"})
    for i, sid in enumerate(["26WE0140-nckuh", "26WE0141-nckuh", "24WE0189-nckuh"]):
        make_case(root, sid, [shared], mrn=f"O{i}")
    for i, sid in enumerate(["26WE0147-nckuh", "26WE0212-nckuh", "26W00001-nckuh", "26W00002-nckuh"]):
        make_case(root, sid, [artifact], mrn=f"N{i}", batch="261111_WES-2")
    make_case(root, "26WE0150T-nckuh", [artifact], mrn="T")
    out = tmp_path / "out"
    assert survey.main(["--root", str(root), "--targets", str(targets.source), "--out", str(out)]) == 0
    old = json.loads((out / "old" / "summary.json").read_text())
    new = json.loads((out / "new" / "summary.json").read_text())
    assert old["group"] == "old" and old["patients"] == 3 and old["denominator"] == 2
    assert new["group"] == "new" and new["patients"] == 4 and new["denominator"] == 3
    # the new-reagent artifact is only compared within the new group: 3 others carry it
    new_events = (out / "new" / "events.tsv").read_text().splitlines()[1:]
    assert len(new_events) == 4 and all("MDM2" in line for line in new_events)
    assert "MDM2" not in (out / "old" / "events.tsv").read_text()
    overview = (out / "overview.md").read_text()
    assert "舊試劑" in overview and "新試劑" in overview and "-nckuh" not in overview
    assert "26WE0150T" not in (out / "new" / "inventory.tsv").read_text()
