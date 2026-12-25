"""Account roles: admin vs user (v10.117)."""
from __future__ import annotations

import sqlite3

import pytest
from fastapi import HTTPException
from fastapi.testclient import TestClient

from app import auth
from app.services import admin_audit, users


@pytest.fixture()
def db(tmp_path, monkeypatch):
    monkeypatch.setattr(users, "_DB_PATH", tmp_path / "users.db")
    monkeypatch.setattr(users, "DATA_ROOT", tmp_path)
    monkeypatch.setattr(admin_audit, "AUDIT_PATH", tmp_path / "admin_audit.jsonl")
    return tmp_path


def test_bootstrap_admin_only_on_migration(db):
    # An existing users.db from before roles: cym becomes admin once.
    c = sqlite3.connect(db / "users.db")
    c.execute("CREATE TABLE users (id INTEGER PRIMARY KEY, username TEXT UNIQUE NOT NULL,"
              " password_hash TEXT NOT NULL, created_at TEXT NOT NULL)")
    c.execute("INSERT INTO users (username, password_hash, created_at) VALUES ('cym','x','t'),('bob','x','t')")
    c.commit()
    c.close()
    roles = {u["username"]: u["role"] for u in users.list_users()}
    assert roles == {"cym": "admin", "bob": "user"}
    # Demoting is kept: the bootstrap does not run again on later connections.
    users.create_user("amy", "pw")
    users.update_user(users.get_by_username("amy")["id"], role="admin")
    users.update_user(users.get_by_username("cym")["id"], role="user")
    assert users.get_by_username("cym")["role"] == "user"


def test_new_database_registration_is_never_admin(db):
    # Anyone can self-register "cym"; on a fresh database that must not grant admin.
    users.list_users()
    users.create_user("cym", "pw")
    assert users.get_by_username("cym")["role"] == "user"


def test_last_admin_cannot_be_removed(db):
    users.create_user("root", "pw")
    rid = users.get_by_username("root")["id"]
    users.update_user(rid, role="admin")
    for change in ({"role": "user"}, {"disabled": True}):
        with pytest.raises(users.LastAdminError):
            users.update_user(rid, **change)
    with pytest.raises(users.LastAdminError):
        users.delete_user(rid)
    users.create_user("two", "pw")
    tid = users.get_by_username("two")["id"]
    users.update_user(tid, role="admin")
    users.update_user(rid, disabled=True)          # another admin remains
    assert users.get_by_id(rid)["disabled"] is True
    with pytest.raises(ValueError):
        users.update_user(tid, role="owner")


def test_job_owner_rule():
    admin = {"username": "a", "role": "admin", "disabled": False}
    alice = {"username": "alice", "role": "user", "disabled": False}
    assert auth.can_manage_job(alice, "alice")
    assert auth.can_manage_job(alice, "")            # legacy job without owner
    assert auth.can_manage_job(admin, "alice")
    assert not auth.can_manage_job(alice, "bob")
    with pytest.raises(HTTPException) as exc:
        auth.check_job_owner(alice, "bob")
    assert exc.value.status_code == 403
    assert not auth.is_admin({"username": "x", "role": "admin", "disabled": True})


@pytest.fixture()
def client(db):
    from app.main import app
    users.create_user("boss", "pw", "管理者")
    users.update_user(users.get_by_username("boss")["id"], role="admin")
    users.create_user("alice", "pw", "Alice")
    return TestClient(app)


def _login(client, name):
    r = client.post("/api/auth/login", json={"username": name, "password": "pw"})
    assert r.status_code == 200, r.text
    return r.json()


ADMIN_ONLY = [
    ("DELETE", "/api/samples/NOPE"),
    ("PUT", "/api/options/categories"),
    ("POST", "/api/inhouse-common-lists/common"),
    ("DELETE", "/api/inhouse-common-lists/common/chr1-1-A-G"),
    ("PUT", "/api/host/settings"),
    ("POST", "/api/references/hpo/update"),
    ("POST", "/api/dragen/litvar2/update"),
    ("POST", "/api/dragen/nf-work/cleanup"),
    ("DELETE", "/api/dragen/outputs/NOPE"),
    ("GET", "/api/secondary/nf-work/cleanup-command"),
    ("POST", "/api/omim/captures/adopt-pending"),
    ("POST", "/api/omim/capture-tokens"),
    ("GET", "/api/admin/users"),
]


def test_user_gets_403_on_admin_endpoints(client):
    me = _login(client, "alice")
    assert me["role"] == "user"
    for method, path in ADMIN_ONLY:
        r = client.request(method, path, json={})
        assert r.status_code == 403, (method, path, r.status_code)
        assert r.json()["detail"] == auth.ADMIN_REQUIRED


def test_admin_account_management(client, db):
    assert _login(client, "boss")["role"] == "admin"
    data = client.get("/api/admin/users").json()
    ids = {u["username"]: u["id"] for u in data["users"]}
    assert data["me"] == ids["boss"] and "password_hash" not in data["users"][0]
    # Own account is protected.
    assert client.put(f"/api/admin/users/{ids['boss']}", json={"role": "user"}).status_code == 400
    assert client.delete(f"/api/admin/users/{ids['boss']}").status_code == 400
    # Promote, then reset password, disable and delete alice.
    r = client.put(f"/api/admin/users/{ids['alice']}", json={"role": "admin"})
    assert r.status_code == 200 and r.json()["user"]["role"] == "admin"
    assert client.post(f"/api/admin/users/{ids['alice']}/password", json={"password": "new"}).status_code == 200
    assert users.verify_user("alice", "new")
    other = TestClient(client.app)
    assert other.post("/api/auth/login", json={"username": "alice", "password": "new"}).status_code == 200
    assert client.put(f"/api/admin/users/{ids['alice']}", json={"disabled": True}).status_code == 200
    # Disabling takes effect on the existing session and on login.
    assert other.get("/api/auth/me").status_code == 401
    r = other.post("/api/auth/login", json={"username": "alice", "password": "new"})
    assert r.status_code == 403 and "停用" in r.json()["detail"]
    assert client.delete(f"/api/admin/users/{ids['alice']}").status_code == 200
    assert users.get_by_username("alice") is None
    actions = [e["action"] for e in client.get("/api/admin/audit").json()["entries"]]
    assert actions == ["user_delete", "user_update", "user_password_reset", "user_update"]


def test_role_change_applies_to_open_session(client):
    other = TestClient(client.app)
    assert _login(other, "alice")["role"] == "user"
    assert other.get("/api/admin/users").status_code == 403
    _login(client, "boss")
    aid = users.get_by_username("alice")["id"]
    client.put(f"/api/admin/users/{aid}", json={"role": "admin"})
    assert other.get("/api/admin/users").status_code == 200
    assert other.get("/api/auth/me").json()["role"] == "admin"
