import asyncio
import hashlib
import io
import json
import sqlite3
import sys
import zipfile
from pathlib import Path

import pytest
from PIL import Image


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "backend"))

from app.services import patient_documents as store


class MemoryUpload:
    def __init__(self, filename: str, content: bytes):
        self.filename = filename
        self._body = io.BytesIO(content)

    async def read(self, size: int = -1) -> bytes:
        return self._body.read(size)

    async def close(self) -> None:
        self._body.close()


@pytest.fixture()
def document_store(tmp_path, monkeypatch):
    documents = tmp_path / "patient_documents"
    phenotype = tmp_path / "patient_phenotype"
    monkeypatch.setattr(store, "PATIENT_DOCUMENTS_DIR", documents)
    monkeypatch.setattr(store, "PHENOTYPE_DIR", phenotype)
    monkeypatch.setattr(store, "PATIENT_DOCUMENTS_MIN_FREE_GB", 0)
    return documents, phenotype


def _image_bytes(fmt="PNG", *, pages=1):
    out = io.BytesIO()
    images = [Image.new("RGB", (40 + i, 30 + i), (120, 20 + i, 40)) for i in range(pages)]
    if pages > 1:
        images[0].save(out, format=fmt, save_all=True, append_images=images[1:])
    else:
        images[0].save(out, format=fmt)
    return out.getvalue()


def _upload(filename, content, *, mrn="12345678", display_name="", user=None):
    return asyncio.run(store.save_upload(
        MemoryUpload(filename, content),
        mrn=mrn,
        display_name=display_name,
        source_sample_id="26WE0001",
        user=user or {"id": 7, "username": "reviewer"},
    ))


def test_upload_rename_preview_download_and_soft_delete(document_store):
    documents, _ = document_store
    saved = _upload(
        "scan.png",
        _image_bytes(),
        display_name="門診截圖.png",
    )

    assert saved["display_name"] == "門診截圖.png"
    assert saved["source_sample_id"] == "26WE0001"
    assert saved["previewable"] is True
    assert saved["image_width"] == 40
    assert store.list_documents("12345678") == [saved]

    preview, preview_info = store.render_preview(saved["id"], page=0)
    assert preview.startswith(b"\x89PNG")
    assert preview_info["image_pages"] == 1

    renamed = store.rename_document(
        saved["id"],
        "追蹤影像.png",
        user={"id": 8, "username": "editor"},
    )
    assert renamed["display_name"] == "追蹤影像.png"
    path, download_info = store.document_file(saved["id"], action="download")
    assert path.is_file()
    assert path.name.startswith(saved["id"])
    assert download_info["display_name"] == "追蹤影像.png"

    result = store.delete_document(
        saved["id"],
        user={"id": 8, "username": "editor"},
    )
    assert result == {"id": saved["id"], "deleted": True}
    assert store.list_documents("12345678") == []
    assert (documents / "trash" / path.name).is_file()

    with sqlite3.connect(documents / "documents.sqlite") as conn:
        actions = [row[0] for row in conn.execute(
            "SELECT action FROM document_events WHERE document_id=? ORDER BY id",
            (saved["id"],),
        )]
    assert actions == ["upload", "preview", "rename", "download", "delete"]


def test_tiff_preview_supports_multiple_pages(document_store):
    _documents, _phenotype = document_store
    saved = _upload(
        "multipage.tiff",
        _image_bytes("TIFF", pages=2),
        display_name="掃描病歷.tiff",
    )

    assert saved["file_format"] == "TIFF"
    assert saved["image_pages"] == 2
    page_two, info = store.render_preview(saved["id"], page=1)
    assert page_two.startswith(b"\x89PNG")
    assert info["image_pages"] == 2
    with pytest.raises(store.InvalidDocument, match="頁碼"):
        store.render_preview(saved["id"], page=2)


def test_download_all_streams_zip_with_display_names(document_store):
    documents, _phenotype = document_store
    first = _upload(
        "scan.png",
        _image_bytes(),
        display_name="門診截圖.png",
    )
    second = _upload(
        "record.pdf",
        b"%PDF-1.4\narchive fixture\n%%EOF\n",
        display_name="病歷摘要.pdf",
    )

    chunks, count = store.stream_archive(
        "12345678",
        user={"id": 8, "username": "downloader"},
    )
    body = b"".join(chunks)

    assert count == 2
    with zipfile.ZipFile(io.BytesIO(body)) as archive:
        assert archive.namelist() == ["門診截圖.png", "病歷摘要.pdf"]
        assert archive.read("門診截圖.png").startswith(b"\x89PNG")
        assert archive.read("病歷摘要.pdf").startswith(b"%PDF-")

    with sqlite3.connect(documents / "documents.sqlite") as conn:
        archived_ids = [row[0] for row in conn.execute(
            """SELECT document_id FROM document_events
               WHERE action='archive_download' ORDER BY id"""
        )]
    assert archived_ids == [first["id"], second["id"]]


def test_pdf_preview_preserves_original_file(document_store):
    _documents, _phenotype = document_store
    saved = _upload(
        "record.pdf",
        b"%PDF-1.4\nminimal test fixture\n%%EOF\n",
        display_name="病歷摘要.pdf",
    )

    assert saved["previewable"] is True
    path, info = store.render_preview(saved["id"])
    assert isinstance(path, Path)
    assert path.read_bytes().startswith(b"%PDF-1.4")
    assert info["content_type"] == "application/pdf"
    with pytest.raises(store.InvalidDocument, match="頁碼"):
        store.render_preview(saved["id"], page=1)


def test_duplicate_content_and_mismatched_extension_are_rejected(document_store):
    _documents, _phenotype = document_store
    content = _image_bytes()
    _upload("first.png", content, display_name="第一張.png")
    with pytest.raises(store.DocumentConflict, match="相同檔案"):
        _upload("second.png", content, display_name="第二張.png")
    with pytest.raises(store.InvalidDocument, match="副檔名"):
        _upload("third.png", _image_bytes(), display_name="錯誤.pdf", mrn="87654321")


def test_mrn_move_moves_documents_and_patient_sidecars(document_store):
    documents, phenotype = document_store
    saved = _upload("scan.png", _image_bytes(), display_name="影像.png", mrn="OLD123")
    phenotype.mkdir(parents=True)
    (phenotype / "OLD123_clinical_presentation.txt").write_text("clinical\n", encoding="utf-8")
    (phenotype / "26WE0001_OLD123_phenotype.txt").write_text("phenotype\n", encoding="utf-8")

    result = store.move_mrn(
        "OLD123",
        "NEW456",
        user={"id": 7, "username": "reviewer"},
    )

    assert result["documents"] == 1
    assert sorted(result["sidecars"]) == [
        "26WE0001_NEW456_phenotype.txt",
        "NEW456_clinical_presentation.txt",
    ]
    assert store.list_documents("OLD123") == []
    assert store.list_documents("NEW456")[0]["id"] == saved["id"]
    assert not (documents / "files" / "OLD123").exists()
    assert (documents / "files" / "NEW456").is_dir()
    assert (phenotype / "NEW456_clinical_presentation.txt").read_text(encoding="utf-8") == "clinical\n"
    assert (phenotype / "26WE0001_NEW456_phenotype.txt").is_file()


def test_mrn_move_refuses_to_merge_existing_patients(document_store):
    _documents, phenotype = document_store
    _upload("old.png", _image_bytes(), display_name="舊病人.png", mrn="OLD123")
    _upload("new.png", _image_bytes("PNG", pages=1) + b"different", display_name="新病人.png", mrn="NEW456")
    phenotype.mkdir(parents=True, exist_ok=True)

    with pytest.raises(store.DocumentConflict, match="不能自動合併"):
        store.move_mrn("OLD123", "NEW456")


def test_mrn_move_refuses_to_merge_sidecar_with_target_documents(document_store):
    _documents, phenotype = document_store
    phenotype.mkdir(parents=True)
    (phenotype / "OLD123_clinical_presentation.txt").write_text("old\n", encoding="utf-8")
    _upload("new.png", _image_bytes(), display_name="新病人.png", mrn="NEW456")

    with pytest.raises(store.DocumentConflict, match="不能自動合併"):
        store.move_mrn("OLD123", "NEW456")
    assert (phenotype / "OLD123_clinical_presentation.txt").is_file()


def test_invalid_and_unsupported_uploads_are_rejected(document_store):
    _documents, _phenotype = document_store
    with pytest.raises(store.InvalidDocument, match="病歷號"):
        _upload("scan.png", _image_bytes(), mrn="bad/mrn")
    with pytest.raises(store.InvalidDocument, match="有效"):
        _upload("notes.bin", b"not an image", mrn="12345678")


@pytest.mark.parametrize("bom", [b"", b"\xef\xbb\xbf"])
def test_utf8_text_round_trip_rename_archive_and_delete(document_store, monkeypatch, bom):
    documents, _ = document_store
    # Exercise UTF-8 characters split between chunks, as well as exact whitespace.
    monkeypatch.setattr(store, "_CHUNK_SIZE", 7)
    content = bom + "  門診摘要\r\nClinical presentation\n\t發展遲緩 🧬\n".encode("utf-8")
    saved = _upload("貼上文字.txt", content, display_name="門診摘要")
    assert saved["file_format"] == "TXT"
    assert saved["display_name"] == "門診摘要.txt"
    assert saved["content_type"] == "text/plain; charset=utf-8"
    assert saved["size_bytes"] == len(content)
    assert saved["previewable"] is True
    assert store.list_documents("12345678") == [saved]
    preview_path, preview_info = store.render_preview(saved["id"])
    assert isinstance(preview_path, Path)
    assert preview_path.read_bytes() == content
    assert preview_info["content_type"] == "text/plain; charset=utf-8"
    with pytest.raises(store.InvalidDocument, match="頁碼"):
        store.render_preview(saved["id"], page=1)

    renamed = store.rename_document(saved["id"], "追蹤紀錄.txt")
    path, info = store.document_file(saved["id"], action="download")
    assert info["display_name"] == renamed["display_name"] == "追蹤紀錄.txt"
    assert path.read_bytes() == content
    chunks, count = store.stream_archive("12345678")
    with zipfile.ZipFile(io.BytesIO(b"".join(chunks))) as archive:
        assert count == 1
        assert archive.read("追蹤紀錄.txt") == content
    store.delete_document(saved["id"])
    assert not store.list_documents("12345678")
    assert (documents / "trash" / path.name).read_bytes() == content


@pytest.mark.parametrize("content", [
    b"", b" \r\n\t", b"\xef\xbb\xbf", b"\xff", b"abc\xe4", b"hello\x00world",
    b"\x89PNG\r\n\x1a\n", b"\x7f\x7f \v\f", b"\xef\xbb\xbf\x7f", b"abc\x1b",
    b"\xe4\x7f\xb8\xad",  # Removing DEL before validation would hide broken UTF-8.
])
def test_invalid_text_is_rejected_without_leaving_files(document_store, content):
    documents, _ = document_store
    with pytest.raises(store.InvalidDocument):
        _upload("notes.txt", content)
    assert not store.list_documents("12345678")
    assert not list((documents / ".incoming").iterdir())
    assert not list((documents / "files").rglob("*.txt"))


def test_text_duplicates_and_name_conflicts_preserve_original(document_store):
    _upload("notes.txt", "第一份摘要".encode(), display_name="摘要.txt")
    with pytest.raises(store.DocumentConflict):
        _upload("another.txt", "第一份摘要".encode(), display_name="另一份.txt")
    with pytest.raises(store.DocumentConflict):
        _upload("other.txt", "不同內容".encode(), display_name="摘要.txt")
    with pytest.raises(store.InvalidDocument, match="副檔名"):
        _upload("other.txt", b"content", display_name="text.pdf")
    original = store.list_documents("12345678")
    assert len(original) == 1
    path, _ = store.document_file(original[0]["id"])
    assert path.read_text() == "第一份摘要"


def test_text_preview_api_streams_plain_text_and_records_preview(document_store):
    from fastapi import FastAPI
    from fastapi.testclient import TestClient
    from app.auth import current_user
    from app.routers.documents import router

    documents, _ = document_store
    content = "中文摘要\n<script>alert('plain text')</script>\n".encode("utf-8")
    saved = _upload("preview.txt", content)
    app = FastAPI()
    app.dependency_overrides[current_user] = lambda: {"id": 7, "username": "reviewer"}
    app.include_router(router)
    with TestClient(app) as client:
        response = client.get(f"/api/documents/{saved['id']}/preview")
    assert response.status_code == 200
    assert response.content == content
    assert response.headers["content-type"] == "text/plain; charset=utf-8"
    assert response.headers["cache-control"] == "private, no-store"
    assert response.headers["x-content-type-options"] == "nosniff"
    assert "content-disposition" not in response.headers
    with sqlite3.connect(documents / "documents.sqlite") as conn:
        actions = [row[0] for row in conn.execute(
            "SELECT action FROM document_events WHERE document_id=? ORDER BY id",
            (saved["id"],),
        )]
    assert actions == ["upload", "preview"]


def _edit(saved, content="更新後的內容\n第二行 🧬\n", display_name="更新摘要.txt", **kwargs):
    return store.update_text_document(
        saved["id"], mrn=saved["mrn"], content=content, display_name=display_name,
        expected_sha256=saved["sha256"], expected_display_name=saved["display_name"],
        user={"id": 8, "username": "editor"}, **kwargs,
    )


def test_emr_text_cleaned_before_hashing_upload_and_edit(document_store, monkeypatch):
    monkeypatch.setattr(store, "_CHUNK_SIZE", 1)
    raw = "\ufeff摘要 \x7f\x7f中文\tA±B\r\n🧬\v第二行\f新頁\n"
    clean = "\ufeff摘要 中文\tA±B\r\n🧬\n第二行\n新頁\n"
    saved = _upload("EMR.TXT", raw.encode())
    path, _ = store.document_file(saved["id"])
    assert path.read_bytes() == clean.encode()
    assert saved["size_bytes"] == len(clean.encode())
    assert saved["sha256"] == hashlib.sha256(clean.encode()).hexdigest()
    with pytest.raises(store.DocumentConflict, match="相同檔案"):
        _upload("paste.txt", clean.encode())

    updated = _edit(saved, content=raw + "補充\x7f")
    expected = (clean + "補充").encode()
    path, _ = store.document_file(updated["id"])
    assert path.read_bytes() == expected
    assert updated["size_bytes"] == len(expected)
    assert updated["sha256"] == hashlib.sha256(expected).hexdigest()
    with pytest.raises(store.InvalidDocument, match="空白"):
        _edit(updated, content="\x7f\t\v\f")
    assert path.read_bytes() == expected


def test_pdf_bytes_not_subject_to_txt_cleanup(document_store):
    content = b"%PDF-1.4\n\x7f\x0b\x0c\x00\xff\n%%EOF"
    saved = _upload("scan.pdf", content)
    path, _ = store.document_file(saved["id"])
    assert path.read_bytes() == content


def test_edit_text_keeps_identity_and_archives_previous_content(document_store):
    documents, _ = document_store
    saved = _upload("original.txt", b"original text", display_name="原始摘要.txt")
    old_path, _ = store.document_file(saved["id"])
    loaded = store.text_document(saved["id"], mrn=saved["mrn"])
    assert loaded == {"document": saved, "content": "original text"}
    updated = _edit(saved)
    for field in ("id", "mrn", "created_at", "created_by_username", "source_sample_id", "original_name"):
        assert updated[field] == saved[field]
    assert updated["updated_by_username"] == "editor"
    assert updated["sha256"] != saved["sha256"]
    assert updated["display_name"] == "更新摘要.txt"
    assert store.list_documents(saved["mrn"]) == [updated]
    new_path, _ = store.document_file(saved["id"])
    assert new_path.read_text(encoding="utf-8") == "更新後的內容\n第二行 🧬\n"
    assert updated["size_bytes"] == new_path.stat().st_size
    assert (documents / "trash" / old_path.name).read_bytes() == b"original text"
    chunks, _ = store.stream_archive(saved["mrn"])
    with zipfile.ZipFile(io.BytesIO(b"".join(chunks))) as archive:
        assert archive.namelist() == ["更新摘要.txt"]
        assert archive.read("更新摘要.txt") == new_path.read_bytes()
    with sqlite3.connect(documents / "documents.sqlite") as conn:
        details = json.loads(conn.execute("SELECT details FROM document_events WHERE action='edit'").fetchone()[0])
    assert details["old_sha256"] == saved["sha256"]
    assert details["sha256"] == updated["sha256"]


def test_text_edit_rejects_stale_content_and_rename(document_store):
    saved = _upload("original.txt", b"original text")
    updated = _edit(saved)
    with pytest.raises(store.DocumentConflict, match="已被修改"):
        _edit(saved, content="過期的覆寫")
    renamed = store.rename_document(updated["id"], "其他人改名.txt")
    with pytest.raises(store.DocumentConflict, match="改名"):
        _edit(updated)
    assert store.text_document(saved["id"], mrn=saved["mrn"])["document"] == renamed


@pytest.mark.parametrize("content,name", [(" ", "new.txt"), ("bad\x00text", "new.txt"), ("valid", "wrong.pdf")])
def test_invalid_text_edit_preserves_original(document_store, content, name):
    saved = _upload("original.txt", b"original text")
    with pytest.raises(store.InvalidDocument):
        _edit(saved, content=content, display_name=name)
    assert store.text_document(saved["id"], mrn=saved["mrn"])["content"] == "original text"
    assert store.list_documents(saved["mrn"]) == [saved]


def test_edit_conflicts_and_transaction_failure_preserve_original(document_store, monkeypatch):
    documents, _ = document_store
    saved = _upload("original.txt", b"original text")
    _upload("other.txt", b"other text")
    for content, name in [("other text", "unique.txt"), ("unique text", "other.txt")]:
        with pytest.raises(store.DocumentConflict):
            _edit(saved, content=content, display_name=name)
    def fail_event(*args, **kwargs):
        raise sqlite3.OperationalError("synthetic audit failure")
    monkeypatch.setattr(store, "_event", fail_event)
    with pytest.raises(sqlite3.OperationalError):
        _edit(saved)
    assert next(row for row in store.list_documents(saved["mrn"]) if row["id"] == saved["id"]) == saved
    assert len(list((documents / "files" / saved["mrn"]).iterdir())) == 2
    assert not list((documents / ".incoming").iterdir())


def test_edit_and_pdf_preview_routes_with_auth_and_patient_checks(document_store):
    from fastapi import FastAPI
    from fastapi.testclient import TestClient
    from starlette.middleware.sessions import SessionMiddleware
    from app.auth import current_user
    from app.routers.documents import router

    saved = _upload("original.txt", b"original text")
    pdf = _upload("record.pdf", b"%PDF-1.4\nfixture\n%%EOF")
    app = FastAPI()
    app.add_middleware(SessionMiddleware, secret_key="synthetic-test")
    app.include_router(router)
    with TestClient(app) as client:
        assert client.get(f"/api/documents/{saved['id']}/text", params={"mrn": saved["mrn"]}).status_code == 401
        app.dependency_overrides[current_user] = lambda: {"id": 8, "username": "editor"}
        response = client.get(f"/api/documents/{saved['id']}/text", params={"mrn": saved["mrn"]})
        assert response.status_code == 200
        assert response.json()["content"] == "original text"
        assert response.headers["cache-control"] == "private, no-store"
        assert client.get(f"/api/documents/{saved['id']}/text", params={"mrn": "WRONG"}).status_code == 409
        payload = {"mrn": saved["mrn"], "display_name": "new.txt", "content": "new text",
                   "expected_sha256": saved["sha256"], "expected_display_name": saved["display_name"]}
        assert client.put(f"/api/documents/{saved['id']}/text", json=payload).status_code == 200
        assert client.put(f"/api/documents/{saved['id']}/text", json=payload).status_code == 409
        assert client.get(f"/api/documents/{pdf['id']}/text", params={"mrn": saved["mrn"]}).status_code == 400
        response = client.get(f"/api/documents/{pdf['id']}/preview")
        assert response.status_code == 200
        assert response.headers["content-type"] == "application/pdf"
        assert response.headers["x-content-type-options"] == "nosniff"
        assert response.headers["cache-control"] == "private, no-store"
        assert response.content.startswith(b"%PDF-")
        store.delete_document(saved["id"])
        assert client.put(f"/api/documents/{saved['id']}/text", json=payload).status_code == 404
