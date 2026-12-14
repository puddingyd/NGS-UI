import pytest

from app.routers import igv
from app.services import igv_siblings


def test_sample_number():
    assert igv_siblings.sample_number("26G00203") == ("26G", 203)
    assert igv_siblings.sample_number("23WE0094R") == ("23WE", 94)
    assert igv_siblings.sample_number("26WE0048_2") == ("26WE", 48)
    assert igv_siblings.sample_number("HG002") is None


def _c(*ids):
    return [{"sample_id": s} for s in ids]


def test_rank_by_number_distance():
    ranked = igv_siblings.rank("26G00203", _c("26G00191", "26G00205", "26G00202", "HG002", "25G00203", "26G00204"))
    assert [c["sample_id"] for c in ranked] == ["26G00202", "26G00204", "26G00205", "26G00191", "25G00203", "HG002"]


def test_rank_sex_first_on_x(monkeypatch):
    sexes = {"26G00203": "XY", "26G00202": "XX", "26G00204": "XY", "26G00205": "", "26G00210": "XY"}
    monkeypatch.setattr(igv_siblings, "sample_sex", lambda sid, source="": sexes.get(sid, ""))
    cands = _c("26G00202", "26G00204", "26G00205", "26G00210")
    assert [c["sample_id"] for c in igv_siblings.rank("26G00203", [dict(c) for c in cands], chrom="chrX")] == \
        ["26G00204", "26G00210", "26G00205", "26G00202"]
    ranked = igv_siblings.rank("26G00203", [dict(c) for c in cands], chrom="chr15")
    assert [c["sample_id"] for c in ranked] == ["26G00202", "26G00204", "26G00205", "26G00210"]
    assert "sex" not in ranked[0]


def test_list_bams_returns_closest_siblings(tmp_path, monkeypatch):
    batch = tmp_path / "WGS_batch"
    for sid in ("26G00191", "26G00192", "26G00203", "26G00204", "26G00199"):
        d = batch / sid / "02_alignment"
        d.mkdir(parents=True)
        (d / f"{sid}.aligned.sorted.bam").write_bytes(b"bam")
    monkeypatch.setattr(igv, "_INHOUSE_BAM_ROOTS", [tmp_path.resolve()])
    monkeypatch.setattr(igv, "_DRAGEN_BAM_ROOTS", [])
    monkeypatch.setattr(igv, "_ALL_BAM_ROOTS", (tmp_path.resolve(),))
    monkeypatch.setattr(igv, "_sidecar_for", lambda sid: {})
    res = igv.list_bams(sample_id="26G00203", chrom="chr15")
    assert res["primary"]["sample_id"] == "26G00203"
    assert [s["sample_id"] for s in res["siblings"]] == ["26G00204", "26G00199"]
    assert [s["sample_id"] for s in res["batch_samples"]] == ["26G00204", "26G00199", "26G00192", "26G00191"]
    with pytest.raises(Exception):
        igv.list_bams(sample_id="26G00203", chrom="chr1;x")
