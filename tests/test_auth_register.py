"""Self-registration from the login page (v10.116)."""
from __future__ import annotations

import sqlite3

import pytest
from fastapi import FastAPI
from fastapi.testclient import TestClient
from starlette.middleware.sessions import SessionMiddleware

from app.routers import auth as auth_router
from app.services import users


@pytest.fixture()
def client(tmp_path, monkeypatch):
    monkeypatch.setattr(users, "_DB_PATH", tmp_path / "users.db")
    monkeypatch.setattr(users, "DATA_ROOT", tmp_path)
    app = FastAPI()
    app.add_middleware(SessionMiddleware, secret_key="test")
    app.include_router(auth_router.router)
    return TestClient(app)


def _reg(client, **kw):
    body = {"username": "alice", "name": "王小明", "password": "secret123"}
    body.update(kw)
    return client.post("/api/auth/register", json=body)


def test_register_logs_in_and_stores_name(client):
    r = _reg(client)
    assert r.status_code == 200
    body = r.json()
    assert body["username"] == "alice" and body["name"] == "王小明"
    assert body["role"] == "user"   # self-registered accounts are never admins
    me = client.get("/api/auth/me").json()
    assert me["username"] == "alice" and me["name"] == "王小明"
    client.post("/api/auth/logout")
    assert client.get("/api/auth/me").status_code == 401
    r = client.post("/api/auth/login", json={"username": "alice", "password": "secret123"})
    assert r.status_code == 200 and r.json()["name"] == "王小明"
    assert _reg(client, username="bob", password="1").status_code == 200
    assert users.list_users()[0]["display_name"] == "王小明"


def test_duplicate_username_conflict(client):
    assert _reg(client).status_code == 200
    r = _reg(client, name="另一人")
    assert r.status_code == 409


@pytest.mark.parametrize("kw", [
    {"username": "ab"},
    {"username": "has space"},
    {"username": "中文帳號"},
    {"name": "   "},
    {"name": "x" * 51},
    {"password": ""},
    {"password": "a" * 73},
])
def test_invalid_input_rejected(client, kw):
    r = _reg(client, **kw)
    assert r.status_code == 400
    assert users.list_users() == []
    assert client.get("/api/auth/me").status_code == 401


def test_old_database_gets_display_name_column(tmp_path, monkeypatch):
    db = tmp_path / "users.db"
    c = sqlite3.connect(db)
    c.execute("CREATE TABLE users (id INTEGER PRIMARY KEY, username TEXT UNIQUE NOT NULL,"
              " password_hash TEXT NOT NULL, created_at TEXT NOT NULL)")
    c.execute("INSERT INTO users VALUES (1, 'old', ?, '2026-01-01')", (users._hash("pw123456"),))
    c.commit(); c.close()
    monkeypatch.setattr(users, "_DB_PATH", db)
    monkeypatch.setattr(users, "DATA_ROOT", tmp_path)
    assert users.verify_user("old", "pw123456")["display_name"] == ""
    assert users.get_by_id(1)["username"] == "old"
    u = users.create_user("new", "pw123456")
    assert u["display_name"] == ""
