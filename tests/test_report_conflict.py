"""Saving a case that someone else saved in between (another browser or host)."""
import json

import pytest
from fastapi import HTTPException

from app import config
from app.routers import samples as samples_router
from app.services import manual_acmg, report_store, sample_loader


@pytest.fixture
def meta(tmp_path, monkeypatch):
    monkeypatch.setattr(config, "DATA_ROOT", tmp_path / "data")
    monkeypatch.setattr(config, "HOST_ROLE", "dgx")
    path = tmp_path / "sample_metadata.json"
    path.write_text(json.dumps({"sample_id": "S1", "lis_id": "S1", "comment": "old"}), encoding="utf-8")
    monkeypatch.setattr(report_store, "_meta_path", lambda _sid: path)
    monkeypatch.setattr(manual_acmg, "sync_observations", lambda *a, **k: None)
    monkeypatch.setattr(sample_loader, "update_case_table_row", lambda sid: None)
    return path


def test_revision_starts_at_zero_and_counts_saves(meta):
    loaded = report_store.load("S1")
    assert loaded["revision"] == 0
    saved = report_store.save("S1", {"comment": "a", "base_revision": 0}, user={"id": 1, "username": "amy"})
    assert saved["revision"] == 1
    assert saved["updated_by"] == "amy"
    assert saved["updated_from"] == "dgx"
    stored = json.loads(meta.read_text(encoding="utf-8"))
    assert stored["report_revision"] == 1
    assert "base_revision" not in stored and "revision" not in stored
    assert report_store.load("S1")["revision"] == 1


def test_stale_base_is_refused_and_keeps_the_stored_report(meta):
    report_store.save("S1", {"comment": "first", "base_revision": 0}, user={"id": 1, "username": "amy"})
    with pytest.raises(report_store.ReportConflict) as caught:
        report_store.save("S1", {"comment": "second", "base_revision": 0}, user={"id": 2, "username": "bob"})
    info = caught.value.info
    assert info["revision"] == 1
    assert info["updated_by"] == "amy"
    assert info["updated_from"] == "dgx"
    stored = json.loads(meta.read_text(encoding="utf-8"))
    assert stored["comment"] == "first"
    assert stored["report_revision"] == 1


def test_payload_without_base_is_accepted(meta):
    """Pages loaded before this version and scripts do not send a revision."""
    report_store.save("S1", {"comment": "a", "base_revision": 0})
    saved = report_store.save("S1", {"comment": "legacy"})
    assert saved["comment"] == "legacy"
    assert saved["revision"] == 2


def test_bad_base_counts_as_conflict(meta):
    with pytest.raises(report_store.ReportConflict):
        report_store.save("S1", {"comment": "x", "base_revision": "nope"})


def test_manual_acmg_save_does_not_move_the_revision(meta):
    report_store.save("S1", {"comment": "a", "base_revision": 0})
    report_store.save_manual_acmg("S1", "chr1-1-A-G", {"revision_id": 1, "classification": "Pathogenic"})
    # The page that saved the ACMG still holds revision 1 and can save.
    saved = report_store.save("S1", {"comment": "b", "base_revision": 1})
    assert saved["revision"] == 2


def test_router_returns_409_with_who_saved(meta):
    report_store.save("S1", {"comment": "first", "base_revision": 0}, user={"id": 1, "username": "amy"})
    with pytest.raises(HTTPException) as caught:
        samples_router.put_report("S1", {"comment": "x", "base_revision": 0}, user={"id": 2, "username": "bob"})
    assert caught.value.status_code == 409
    detail = caught.value.detail
    assert detail["code"] == "report_conflict"
    assert detail["revision"] == 1
    assert detail["updated_by"] == "amy"
