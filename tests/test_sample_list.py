"""sample_loader.list_index(): same rows as the old full read, but metadata
is opened again only for cases whose files changed."""
import json
import os

import pytest

from app import config
from app.services import sample_layout, sample_loader


@pytest.fixture
def roots(tmp_path, monkeypatch):
    monkeypatch.setattr(config, "PIPELINE_OUT_ROOT", tmp_path / "unified")
    monkeypatch.setattr(config, "LEGACY_TERTIARY_OUTPUT_ROOT", tmp_path / "legacy")
    monkeypatch.setattr(config, "LEGACY_PIPELINE_OUT_ROOT", tmp_path / "old_pipeline")
    config.PIPELINE_OUT_ROOT.mkdir()
    return tmp_path


def make(sid, *, layout=3, meta=None, raw=True, legacy_ui=False):
    if legacy_ui:
        directory = config.LEGACY_TERTIARY_OUTPUT_ROOT / sid
        directory.mkdir(parents=True)
        if meta is not None:
            (directory / "sample_metadata.json").write_text(json.dumps(meta))
        if raw:
            (directory / "snv_indel.annotated.tsv").write_text("x\n")
        return directory / "sample_metadata.json"
    sample = config.PIPELINE_OUT_ROOT / sid
    post = sample / "08_postprocessing"
    post.mkdir(parents=True)
    prefix = f"{sid}." if layout == 3 else ""
    if layout:
        (post / f"{prefix}layout.json").write_text(json.dumps({"layout_version": layout}))
    if raw:
        (sample / "03_acmg").mkdir()
        (sample / "03_acmg" / f"{sid}.snv_indel.acmg.tsv").write_text("x\n")
    path = post / f"{prefix}sample_metadata.json"
    if meta is not None:
        path.write_text(json.dumps(meta))
    return path


def old_list_index():
    """The full read list_index() did before (one open per file per case)."""
    out = []
    for sample_id in sorted(sample_layout.iter_sample_ids()):
        meta_path = sample_layout.state_file(sample_id, "sample_metadata.json")
        if not meta_path.exists():
            continue
        meta = sample_loader._read_json_or(meta_path, {}) or {}
        out.append({
            "sample_id": meta.get("sample_id") or sample_id,
            "lis_id": meta.get("lis_id") or sample_id,
            "name": meta.get("name", ""),
            "mrn": meta.get("mrn", ""),
            "sex": meta.get("sex", ""),
            "test_type": sample_loader._effective_test_type(meta, sample_id),
            "category": meta.get("category", ""),
            "run_date": meta.get("run_date", ""),
            "created_at": meta.get("created_at", ""),
            "tags": meta.get("tags", []),
            "has_completed": sample_layout.snv_raw_tsv(sample_id).is_file(),
            "tertiary_dir": sample_id,
        })
    out.sort(key=lambda r: (r.get("created_at") or "", r.get("lis_id") or ""), reverse=True)
    return out


@pytest.fixture
def opened(monkeypatch):
    calls = []
    real = sample_loader._sample_list_row

    def counting(sid, path):
        calls.append(sid)
        return real(sid, path)
    monkeypatch.setattr(sample_loader, "_sample_list_row", counting)
    return calls


def test_same_rows_as_the_full_read(roots):
    make("26WE0001", meta={"name": "A", "created_at": "2026-01-02", "category": "GI", "test_type": "WES"})
    make("26WE0002", layout=2, meta={"name": "B", "created_at": "2026-01-03"})
    make("26T00003", meta={"created_at": "2026-01-01", "test_type": "WGS"}, raw=False)
    make("26WE0004", meta=None)                        # pipeline output, not registered
    make("26WE0005", layout=0, meta={"name": "no marker"})
    make("25WE0006", legacy_ui=True, meta={"name": "legacy", "created_at": "2025-05-05"})
    (config.PIPELINE_OUT_ROOT / "_index.json").write_text("[]")
    (config.PIPELINE_OUT_ROOT / ".staging").mkdir()
    bad = make("26WE0007", meta={})
    bad.write_text("{broken")
    expected = old_list_index()
    assert [r["tertiary_dir"] for r in expected] == [
        "26WE0002", "26WE0001", "26T00003", "25WE0006", "26WE0007", "26WE0005"]
    assert sample_loader.list_index() == expected
    assert sample_loader.list_index() == expected           # from the cache
    assert json.loads((config.PIPELINE_OUT_ROOT / "_index.json").read_text()) == expected
    assert sample_loader._registered_sample_ids() == {r["tertiary_dir"] for r in expected}


def test_only_changed_cases_are_read_again(roots, opened):
    a = make("26WE0001", meta={"name": "A", "created_at": "2026-01-01"})
    make("26WE0002", meta={"name": "B", "created_at": "2026-01-02"})
    make("26WE0003", meta=None, raw=False)
    sample_loader.list_index()
    assert sorted(opened) == ["26WE0001", "26WE0002"]

    opened.clear()
    sample_loader.list_index()
    assert opened == []

    a.write_text(json.dumps({"name": "A renamed", "created_at": "2026-01-01"}))
    rows = sample_loader.list_index()
    assert opened == ["26WE0001"]
    assert [r["name"] for r in rows] == ["B", "A renamed"]

    opened.clear()
    sample_dir = config.PIPELINE_OUT_ROOT / "26WE0003"
    (sample_dir / "08_postprocessing" / "26WE0003.sample_metadata.json").write_text(
        json.dumps({"name": "C", "created_at": "2026-01-03"}))
    assert [r["name"] for r in sample_loader.list_index()] == ["C", "B", "A renamed"]
    assert opened == ["26WE0003"]
    assert sample_loader.list_index()[0]["has_completed"] is False

    # Output arrives later: the layout marker changes, so the row is redone.
    opened.clear()
    marker = sample_dir / "08_postprocessing" / "26WE0003.layout.json"
    os.utime(marker, ns=(1, 1))
    (sample_dir / "03_acmg").mkdir()
    (sample_dir / "03_acmg" / "26WE0003.snv_indel.acmg.tsv").write_text("x\n")
    marker.write_text(json.dumps({"layout_version": 3}))
    assert sample_loader.list_index()[0]["has_completed"] is True
    assert opened == ["26WE0003"]

    opened.clear()
    a.unlink()
    assert [r["name"] for r in sample_loader.list_index()] == ["C", "B"]
    assert opened == []


def test_options_use_the_sample_list_and_fall_back_on_bad_metadata(roots, tmp_path, monkeypatch):
    from app.services import category_store
    monkeypatch.setattr(config, "DATA_ROOT", tmp_path / "data")
    make("26WE0001", meta={"category": "GI"})
    make("26WE0002", meta={"category": "GI"})
    make("26WE0003", meta={"category": "Rare"})
    result = category_store.options()
    assert result == category_store._snapshot()[3]
    assert result["category_counts"]["GI"] == 2 and result["category_options"][0] == "GI"
    make("26WE0004", meta={}).write_text("{broken")
    with pytest.raises(json.JSONDecodeError):
        category_store.options()
