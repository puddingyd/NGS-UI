"""In-house CNV frequency table (backend/app/services/cnv_recurrence.py)."""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "backend"))

from app import config  # noqa: E402
from app.services import cnv_recurrence as cr  # noqa: E402

HEADER = ["AnnotSV_ID", "SV_chrom", "SV_start", "SV_end", "SV_type", "FILTER", "FORMAT", "SAMPLE",
          "Annotation_mode", "Gene_name"]


def _ts(text):
    return cr.parse_since(text)


def make_case(root: Path, sid: str, events, *, mrn="", when="2026-12-05T10:00", pipeline="nckuh",
              gcnv_when=None, tertiary_when=None, seq="WES"):
    """events: (chrom, start, end, type, cn) with 1-based AnnotSV coordinates."""
    src = sid.rsplit("-", 1)[0]
    sample = root / sid
    post = sample / "08_postprocessing"
    post.mkdir(parents=True)
    second = root.parent / "nextflow_output" / "batch" / src
    vcf = second / "04_snv_indel" / f"{src}.ensemble.fixed.vcf.gz"
    vcf.parent.mkdir(parents=True)
    vcf.write_text("")
    bam = second / "02_alignment" / f"{src}.aligned.sorted.bam"
    bam.parent.mkdir(parents=True)
    bam.write_text("")
    os.utime(bam, (_ts(when), _ts(when)))
    gcnv = second / "05_cnv_sv" / f"{src}.gcnv.vcf.gz"
    gcnv.parent.mkdir(parents=True)
    gcnv.write_text("")
    g = _ts(gcnv_when or when)
    os.utime(gcnv, (g, g))
    (post / f"{sid}.pipeline_source.json").write_text(json.dumps({
        "source_sample_id": src, "source_vcf_path": str(vcf), "pipeline_type": pipeline, "seq_type": seq}))
    (post / f"{sid}.sample_metadata.json").write_text(json.dumps({"mrn": mrn}))
    rows = ["\t".join(HEADER)]
    for i, (chrom, start, end, sv_type, cn) in enumerate(events):
        gt = "1/1" if cn == 0 else "0/1"
        full = {"AnnotSV_ID": f"{sid}_{i}", "SV_chrom": chrom, "SV_start": start, "SV_end": end,
                "SV_type": sv_type, "FILTER": "PASS", "FORMAT": "GT:CN", "SAMPLE": f"{gt}:{cn}",
                "Annotation_mode": "full", "Gene_name": "G"}
        rows.append("\t".join(str(full[h]) for h in HEADER))
        rows.append("\t".join(str(dict(full, Annotation_mode="split")[h]) for h in HEADER))
    cnv = sample / "06_cnv_sv" / f"{src}.cnv.annotated.tsv"
    cnv.parent.mkdir(parents=True)
    cnv.write_text("\n".join(rows) + "\n")
    t = _ts(tertiary_when or when) + 60
    os.utime(cnv, (t, t))
    return sample


@pytest.fixture()
def targets(tmp_path, monkeypatch):
    # targets every 1 kb on chr1 (1000-1100, 2000-2100, …)
    bed = tmp_path / "targets.bed"
    bed.write_text("".join(f"chr1\t{k * 1000}\t{k * 1000 + 100}\n" for k in range(1, 41)))
    monkeypatch.setattr(config, "CNV_RECURRENCE_TARGETS", str(bed), raising=False)
    return cr.load_targets(bed)


def test_reagent_groups():
    assert cr.reagent_group("23WE0001-nckuh") == "old"
    assert cr.reagent_group("25W0100") == "old"
    assert cr.reagent_group("26WE0146-nckuh") == "old"
    assert cr.reagent_group("26WE0147-nckuh") == "new"
    assert cr.reagent_group("26W0001") == "new"
    assert cr.reagent_group("27WE0001") == "new"
    assert cr.reagent_group("26T01234") == ""


def test_same_event_rules(targets):
    chrom = "chr1"
    # 70% reciprocal by captured bases: 3-8 kb vs 4-9 kb → 5/6 targets shared
    assert cr.same_event(targets, chrom, (2900, 8200), [(3900, 9200)])
    # 3-4 kb vs 3-20 kb: too small a share of the big side …
    assert not cr.same_event(targets, chrom, (2900, 20200), [(2900, 4200)])
    # … but the small event lies entirely inside the big one
    assert cr.same_event(targets, chrom, (2900, 4200), [(2900, 20200)])
    # the other patient's broken pieces are joined first
    assert cr.same_event(targets, chrom, (2900, 8200), [(2900, 5200), (5900, 8200)])
    # no captured base on either side: genomic bp instead
    assert cr.same_event(targets, chrom, (100500, 100900), [(100400, 100950)])


def test_case_contribution_rules(tmp_path):
    root = tmp_path / "tertiary_output"
    root.mkdir()
    ev = [("chr1", 3001, 8100, "DEL", 1)]
    make_case(root, "26WE0001-nckuh", ev, mrn="A")
    make_case(root, "26WE0002-nckuh", ev, when="2026-11-20T10:00")
    make_case(root, "26WE0003-nckuh", ev, gcnv_when="2026-12-01T10:00", when="2026-12-05T10:00")
    make_case(root, "26WE0004-nckuh", ev, when="2026-12-05T10:00", tertiary_when="2026-12-01T00:00")
    make_case(root, "26WE0005-dragen", ev, pipeline="dragen")
    make_case(root, "26WE0006T-nckuh", ev)
    make_case(root, "26T00001-nckuh", ev)
    out = {sid: cr.case_contribution(root / sid, sid, roster={})
           for sid in sorted(p.name for p in root.iterdir())}
    ok = out["26WE0001-nckuh"]
    assert ok["status"] == "ok" and ok["reagent"] == "old" and ok["patient"] == "mrn:A"
    assert "alt-aware" in out["26WE0002-nckuh"]["reason"]
    assert "gCNV 早於 BAM" in out["26WE0003-nckuh"]["reason"]
    assert "三級" in out["26WE0004-nckuh"]["reason"]
    assert "DRAGEN" in out["26WE0005-dragen"]["reason"]
    assert "T" in out["26WE0006T-nckuh"]["reason"]
    assert out["26T00001-nckuh"]["status"] == "skip"
    assert cr.read_segments(next((root / "26WE0001-nckuh" / "06_cnv_sv").glob("*.tsv"))) == [
        ("chr1", "DEL", 3000, 8100)]


def test_table_and_annotate(tmp_path, targets, monkeypatch):
    monkeypatch.setattr(cr, "MIN_PATIENTS", 4)
    root = tmp_path / "tertiary_output"
    root.mkdir()
    db = tmp_path / "cnv_recurrence.sqlite"
    common = ("chr1", 3001, 8100, "DEL", 1)
    # old reagent: 5 patients, 3 carry the common deletion (one as two pieces, one twice)
    make_case(root, "25WE0001-nckuh", [common], mrn="A")
    make_case(root, "25WE0002-nckuh", [("chr1", 3001, 5100, "DEL", 1), ("chr1", 6001, 8100, "DEL", 0)], mrn="B")
    make_case(root, "25WE0003-nckuh", [common], mrn="C")
    make_case(root, "25WE0003_2-nckuh", [common], mrn="C", when="2026-12-02T10:00")
    make_case(root, "25WE0004-nckuh", [("chr1", 30001, 31100, "DUP", 3)], mrn="D")
    make_case(root, "25WE0005-nckuh", [], mrn="E")
    # new reagent: the same deletion does not count for old-reagent cases
    for i in range(1, 4):
        make_case(root, f"26WE{150 + i:04d}-nckuh", [common], mrn=f"N{i}")
    make_case(root, "26WE0009-nckuh", [common], mrn="X", when="2026-11-01T10:00")   # before the fix

    summary = cr.update_locked(None, db=db, root=root, prune=True, roster={})
    assert summary["patients"] == {"old": 5, "new": 3}
    assert "26WE0009-nckuh" in summary["skipped"]
    again = cr.update_locked(None, db=db, root=root, prune=True, roster={})
    assert again["unchanged"] and not again["added"] and not again["updated"]

    # case of patient E (no CNV of its own) gets values: 4 other old patients, 3 carry it
    variants = {
        "seg1": {"id": "seg1", "CHROM": "1", "POS": 3001, "END": 5100, "sv_type": "DEL"},
        "seg2": {"id": "seg2", "CHROM": "1", "POS": 5201, "END": 8100, "sv_type": "DEL"},
        "rare": {"id": "rare", "CHROM": "1", "POS": 900001, "END": 901100, "sv_type": "DEL"},
    }
    info = cr.annotate("25WE0005-nckuh", variants, db=db, sample_dir=root / "25WE0005-nckuh")
    assert info["enabled"] and info["group"] == "old" and info["patients"] == 4
    assert variants["seg1"]["cnv_recurrence"]["count"] == 3          # inside each carrier's event
    assert variants["rare"]["cnv_recurrence"] == {"count": 0, "patients": 4, "fraction": 0.0, "common": False}
    merged = next(iter(info["merges"].values()))
    assert merged == {"count": 3, "patients": 4, "fraction": 0.75, "common": True, "marked": []}
    assert next(iter(info["merges"])).startswith("MERGED-CNV-1-3001-8100-DEL")

    # the case's own patient is not counted (A carries it; 2 others do)
    own = {"x": {"id": "x", "CHROM": "chr1", "POS": 3001, "END": 8100, "sv_type": "DEL"}}
    info = cr.annotate("25WE0001-nckuh", own, db=db, sample_dir=root / "25WE0001-nckuh")
    assert info["patients"] == 4 and own["x"]["cnv_recurrence"]["count"] == 2

    # new-reagent group below the minimum: nothing shown
    new = {"x": {"id": "x", "CHROM": "chr1", "POS": 3001, "END": 8100, "sv_type": "DEL"}}
    info = cr.annotate("26WE0151-nckuh", new, db=db, sample_dir=root / "26WE0151-nckuh")
    assert not info["enabled"] and info["group"] == "new" and "cnv_recurrence" not in new["x"]
    assert "滿 4 人" in info["reason"]

    # DRAGEN cases are out of scope
    make_case(root, "25WE0099-dragen", [], pipeline="dragen")
    info = cr.annotate("25WE0099-dragen", {}, db=db, sample_dir=root / "25WE0099-dragen")
    assert not info["enabled"] and "DRAGEN" in info["reason"]

    # removal (pipeline output deleted)
    cr.update_locked([], remove=["25WE0001-nckuh"], db=db, root=root)
    assert cr.status(db)["patients"]["old"] == 4


def test_marked_causative_elsewhere(tmp_path, targets, monkeypatch):
    """A common event stays visible when another case marked the same event 1."""
    monkeypatch.setattr(cr, "MIN_PATIENTS", 4)
    root = tmp_path / "tertiary_output"
    root.mkdir()
    db = tmp_path / "cnv.sqlite"
    common = ("chr1", 3001, 8100, "DEL", 1)
    for i in range(1, 5):
        make_case(root, f"25WE000{i}-nckuh", [common], mrn=f"P{i}")
    make_case(root, "25WE0005-nckuh", [], mrn="E")
    cr.update_locked(None, db=db, root=root, prune=True, roster={})

    def load(sid):
        v = {"x": {"id": "x", "CHROM": "chr1", "POS": 3001, "END": 8100, "sv_type": "DEL"}}
        cr.annotate(sid, v, db=db, sample_dir=root / sid)
        return v["x"]["cnv_recurrence"]

    assert load("25WE0005-nckuh")["common"] and load("25WE0005-nckuh")["marked"] == []
    tsv = root / "25WE0002-nckuh" / "06_cnv_sv" / "25WE0002.cnv.annotated.tsv"
    # status 2 / C do not carry over to other cases; SNV keys are ignored
    statuses = {"25WE0002-nckuh_0": "2", "chr1-100-A-G": "1"}
    assert not cr.sync_marked("25WE0002-nckuh", statuses, db=db, cnv_tsv=tsv)
    assert load("25WE0005-nckuh")["marked"] == []
    statuses["25WE0002-nckuh_0"] = "1"
    assert cr.sync_marked("25WE0002-nckuh", statuses, db=db, cnv_tsv=tsv)
    assert not cr.sync_marked("25WE0002-nckuh", statuses, db=db, cnv_tsv=tsv)   # unchanged
    assert load("25WE0005-nckuh")["marked"] == ["25WE0002-nckuh"]
    assert load("25WE0002-nckuh")["marked"] == []          # its own mark is handled in the page
    # a merged parent marked 1 (coordinates from the merge ID)
    cr.sync_marked("25WE0003-nckuh", {"MERGED-CNV-1-3001-8100-DEL": "1"}, db=db)
    assert load("25WE0005-nckuh")["marked"] == ["25WE0002-nckuh", "25WE0003-nckuh"]
    # a different event in the marking case does not protect this one
    small = {"x": {"id": "x", "CHROM": "chr1", "POS": 30001, "END": 31100, "sv_type": "DEL"}}
    cr.sync_marked("25WE0004-nckuh", {"MERGED-CNV-1-30001-31100-DUP": "1"}, db=db)
    cr.annotate("25WE0005-nckuh", small, db=db, sample_dir=root / "25WE0005-nckuh")
    assert "marked" not in small["x"]["cnv_recurrence"]
    # unmarking and unregistering remove the entries
    assert cr.sync_marked("25WE0002-nckuh", {"25WE0002-nckuh_0": ""}, db=db, cnv_tsv=tsv)
    assert cr.forget_marked("25WE0003-nckuh", db=db)
    assert load("25WE0005-nckuh")["marked"] == []


def test_no_table_yet(tmp_path):
    root = tmp_path / "tertiary_output"
    root.mkdir()
    make_case(root, "25WE0001-nckuh", [])
    info = cr.annotate("25WE0001-nckuh", {}, db=tmp_path / "none.sqlite", sample_dir=root / "25WE0001-nckuh")
    assert not info["enabled"] and "尚未建立" in info["reason"]


def test_dry_run_reports_projected_patients(tmp_path):
    root = tmp_path / "tertiary_output"
    root.mkdir()
    db = tmp_path / "cnv.sqlite"
    make_case(root, "25WE0001-nckuh", [("chr1", 3001, 8100, "DEL", 1)], mrn="A")
    make_case(root, "26WE0150-nckuh", [], mrn="B")
    make_case(root, "26WE0151-nckuh", [], mrn="B")       # same patient
    dry = cr.update_locked(None, db=db, root=root, prune=True, dry_run=True, roster={})
    assert len(dry["added"]) == 3 and dry["patients"] == {"old": 1, "new": 1}
    assert cr.status(db)["patients"] == {"old": 0, "new": 0}


def test_case_report(tmp_path):
    import importlib.util
    spec = importlib.util.spec_from_file_location("update_cnv_recurrence", REPO / "scripts/update_cnv_recurrence.py")
    cli = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(cli)
    root = tmp_path / "tertiary_output"
    root.mkdir()
    make_case(root, "25WE0001-nckuh", [("chr1", 3001, 8100, "DEL", 1)], mrn="A")
    make_case(root, "25WE0002-nckuh", [], when="2026-11-20T10:00")
    make_case(root, "26T00001-nckuh", [])
    out = tmp_path / "cases.tsv"
    assert cli.main(["--all", "--dry-run", "--root", str(root), "--db", str(tmp_path / "x.sqlite"),
                     "--report", str(out)]) == 0
    rows = [line.split("\t") for line in out.read_text().splitlines()]
    assert rows[0][0] == "category"
    assert rows[1][:3] == ["納入（新加入）", "25WE0001-nckuh", "舊試劑"]
    assert rows[1][4] == "2026-12-05 10:00" and rows[1][6] == "2026-12-05 10:01"
    assert rows[2][0] == "二級分析早於 alt-aware 修正" and rows[2][4] == "2026-11-20 10:00"
    assert rows[3][0].startswith("檢體編號不在納入範圍")
