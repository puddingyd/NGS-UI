"""SQLite-backed user store with bcrypt hashing.

Single-table schema: id / username / password_hash / created_at /
display_name (v10.116, self-registration) / role / disabled (v10.117).
Older DBs get the new columns on first connect. DB lives at
`data/users.db`. Accounts are created via `python -m app create-user` or
the login page's 註冊 form; new accounts are always role "user".

Roles: "admin" or "user". When the role column is first added, the
account named BOOTSTRAP_ADMIN (env NGS_UI_BOOTSTRAP_ADMIN, default "cym")
becomes admin if it already exists. It is deliberately not granted to an
account registered later under that name (anyone can self-register);
use `python -m app set-role NAME admin` instead.
"""
from __future__ import annotations

import os
import secrets
import sqlite3
from datetime import datetime, timezone
from pathlib import Path

import bcrypt

from ..config import DATA_ROOT


_DB_PATH = DATA_ROOT / "users.db"
_BCRYPT_MAX_BYTES = 72  # bcrypt's hard cap; we surface a clear error instead
ROLES = ("admin", "user")
BOOTSTRAP_ADMIN = (os.environ.get("NGS_UI_BOOTSTRAP_ADMIN") or "cym").strip()


def _hash(password: str) -> str:
    if len(password.encode("utf-8")) > _BCRYPT_MAX_BYTES:
        raise ValueError(f"password must be ≤ {_BCRYPT_MAX_BYTES} bytes (bcrypt limit)")
    return bcrypt.hashpw(password.encode("utf-8"), bcrypt.gensalt()).decode("utf-8")


def _verify(password: str, hashed: str) -> bool:
    try:
        return bcrypt.checkpw(password.encode("utf-8"), hashed.encode("utf-8"))
    except (ValueError, TypeError):
        return False


def _conn() -> sqlite3.Connection:
    DATA_ROOT.mkdir(parents=True, exist_ok=True)
    c = sqlite3.connect(_DB_PATH)
    c.row_factory = sqlite3.Row
    c.execute("""
        CREATE TABLE IF NOT EXISTS users (
            id            INTEGER PRIMARY KEY,
            username      TEXT UNIQUE NOT NULL,
            password_hash TEXT NOT NULL,
            created_at    TEXT NOT NULL
        )
    """)
    cols = {r[1] for r in c.execute("PRAGMA table_info(users)")}
    if "display_name" not in cols:
        _add_column(c, "display_name TEXT NOT NULL DEFAULT ''")
    if "disabled" not in cols:
        _add_column(c, "disabled INTEGER NOT NULL DEFAULT 0")
    if "role" not in cols:
        if _add_column(c, "role TEXT NOT NULL DEFAULT 'user'") and BOOTSTRAP_ADMIN:
            c.execute("UPDATE users SET role='admin' WHERE username=?", (BOOTSTRAP_ADMIN,))
        c.commit()
    return c


def _add_column(c: sqlite3.Connection, spec: str) -> bool:
    """ALTER TABLE ADD COLUMN; False when another process added it first."""
    try:
        c.execute(f"ALTER TABLE users ADD COLUMN {spec}")
    except sqlite3.OperationalError as exc:
        if "duplicate column" in str(exc).lower():
            return False
        raise
    c.commit()
    return True


_USER_COLS = "id, username, display_name, role, disabled, created_at"


def _row(row) -> dict:
    out = dict(row)
    out.pop("password_hash", None)
    out["disabled"] = bool(out.get("disabled"))
    out["role"] = out.get("role") if out.get("role") in ROLES else "user"
    return out


def create_user(username: str, password: str, display_name: str = "") -> dict:
    """Insert a user. Raises ValueError on bad input and
    sqlite3.IntegrityError when the username is taken."""
    if not username or not password:
        raise ValueError("username + password required")
    h = _hash(password)
    now = datetime.now(timezone.utc).isoformat(timespec="seconds")
    with _conn() as c:
        c.execute(
            "INSERT INTO users(username, password_hash, created_at, display_name) "
            "VALUES (?,?,?,?)",
            (username, h, now, (display_name or "").strip()),
        )
        row = c.execute(
            f"SELECT {_USER_COLS} FROM users WHERE username=?",
            (username,),
        ).fetchone()
    return _row(row)


def verify_user(username: str, password: str) -> dict | None:
    with _conn() as c:
        row = c.execute(
            f"SELECT {_USER_COLS}, password_hash FROM users WHERE username=?",
            (username,),
        ).fetchone()
    if not row or not _verify(password, row["password_hash"]):
        return None
    return _row(row)


def get_by_id(user_id: int) -> dict | None:
    with _conn() as c:
        row = c.execute(
            f"SELECT {_USER_COLS} FROM users WHERE id=?",
            (user_id,),
        ).fetchone()
    return _row(row) if row else None


def list_users() -> list[dict]:
    with _conn() as c:
        rows = c.execute(
            f"SELECT {_USER_COLS} FROM users ORDER BY id"
        ).fetchall()
    return [_row(r) for r in rows]


class LastAdminError(ValueError):
    """The change would leave no active administrator."""


def _check_admins_remain(c: sqlite3.Connection, user_id: int) -> None:
    left = c.execute(
        "SELECT COUNT(*) FROM users WHERE role='admin' AND disabled=0 AND id<>?",
        (user_id,),
    ).fetchone()[0]
    if left < 1:
        raise LastAdminError("至少要保留一位啟用中的管理者")


def update_user(user_id: int, *, role: str | None = None,
                disabled: bool | None = None) -> dict:
    """Change role and/or disabled; refuses to leave no active admin.
    Raises KeyError when the user does not exist."""
    if role is not None and role not in ROLES:
        raise ValueError("權限只能是 admin 或 user")
    with _conn() as c:
        c.execute("BEGIN IMMEDIATE")
        row = c.execute(f"SELECT {_USER_COLS} FROM users WHERE id=?", (user_id,)).fetchone()
        if not row:
            raise KeyError(user_id)
        cur = _row(row)
        new_role = role if role is not None else cur["role"]
        new_disabled = bool(disabled) if disabled is not None else cur["disabled"]
        if cur["role"] == "admin" and not cur["disabled"] and (new_role != "admin" or new_disabled):
            _check_admins_remain(c, user_id)
        c.execute("UPDATE users SET role=?, disabled=? WHERE id=?",
                  (new_role, int(new_disabled), user_id))
        row = c.execute(f"SELECT {_USER_COLS} FROM users WHERE id=?", (user_id,)).fetchone()
    return _row(row)


def set_password(user_id: int, password: str) -> None:
    if not password:
        raise ValueError("請輸入密碼")
    h = _hash(password)
    with _conn() as c:
        cur = c.execute("UPDATE users SET password_hash=? WHERE id=?", (h, user_id))
        if cur.rowcount == 0:
            raise KeyError(user_id)


def delete_user(user_id: int) -> dict:
    with _conn() as c:
        c.execute("BEGIN IMMEDIATE")
        row = c.execute(f"SELECT {_USER_COLS} FROM users WHERE id=?", (user_id,)).fetchone()
        if not row:
            raise KeyError(user_id)
        cur = _row(row)
        if cur["role"] == "admin" and not cur["disabled"]:
            _check_admins_remain(c, user_id)
        c.execute("DELETE FROM users WHERE id=?", (user_id,))
    return cur


def get_by_username(username: str) -> dict | None:
    with _conn() as c:
        row = c.execute(f"SELECT {_USER_COLS} FROM users WHERE username=?", (username,)).fetchone()
    return _row(row) if row else None


def session_secret() -> str:
    """Read the cookie-signing secret. Lazily generated on first run."""
    env = os.environ.get("SESSION_SECRET")
    if env:
        return env
    p = DATA_ROOT / "session_secret"
    if p.exists():
        return p.read_text(encoding="utf-8").strip()
    DATA_ROOT.mkdir(parents=True, exist_ok=True)
    s = secrets.token_urlsafe(48)
    p.write_text(s, encoding="utf-8")
    p.chmod(0o600)
    return s
