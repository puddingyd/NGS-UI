from __future__ import annotations

import logging
import re
import sqlite3

from fastapi import APIRouter, Depends, HTTPException, Request

from ..auth import current_user
from ..services import users

router = APIRouter(prefix="/api/auth", tags=["auth"])
log = logging.getLogger(__name__)

USERNAME_RE = re.compile(r"^[A-Za-z0-9._-]{3,32}$")
NAME_MAX = 50


def _login_session(request: Request, user: dict) -> dict:
    request.session["user_id"] = user["id"]
    request.session["username"] = user["username"]
    return _me(user)


def _me(user: dict) -> dict:
    return {"username": user["username"], "id": user["id"],
            "name": user.get("display_name") or "", "role": user.get("role") or "user"}


@router.post("/login")
def login(request: Request, payload: dict):
    username = (payload or {}).get("username", "").strip()
    password = (payload or {}).get("password", "")
    user = users.verify_user(username, password)
    if not user:
        raise HTTPException(401, "incorrect username or password")
    if user.get("disabled"):
        raise HTTPException(403, "此帳號已停用，請聯絡管理者")
    return _login_session(request, user)


@router.post("/register")
def register(request: Request, payload: dict):
    """Self-registration from the login page. Accounts are usable at
    once (no approval step); the new user is logged in directly."""
    payload = payload or {}
    username = str(payload.get("username") or "").strip()
    name = " ".join(str(payload.get("name") or "").split())
    password = str(payload.get("password") or "")
    if not USERNAME_RE.match(username):
        raise HTTPException(400, "帳號需為 3–32 個英文字母、數字或 . _ -")
    if not name or len(name) > NAME_MAX:
        raise HTTPException(400, f"請輸入姓名（最多 {NAME_MAX} 字）")
    if not password:
        raise HTTPException(400, "請輸入密碼")
    if len(password.encode("utf-8")) > 72:
        raise HTTPException(400, "密碼太長（最多 72 bytes）")
    try:
        user = users.create_user(username, password, display_name=name)
    except sqlite3.IntegrityError:
        raise HTTPException(409, "此帳號已被使用")
    except ValueError as exc:
        raise HTTPException(400, str(exc))
    client = request.client.host if request.client else "-"
    log.info("auth register username=%s id=%s from=%s", username, user["id"], client)
    return _login_session(request, user)


@router.post("/logout")
def logout(request: Request):
    request.session.clear()
    return {"ok": True}


@router.get("/me")
def me(user: dict = Depends(current_user)):
    return _me(user)
