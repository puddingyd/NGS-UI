"""Auth dependencies.

Uses Starlette SessionMiddleware (signed cookie) so we don't need a
session table. Session contents: {"user_id": int, "username": str}.

The user row is re-read on every request, so role changes, disabling and
deleting an account take effect immediately (no re-login needed).
"""
from __future__ import annotations

from fastapi import Depends, HTTPException, Request

from .services import users

ADMIN_REQUIRED = "需要管理者權限"


def current_user(request: Request) -> dict:
    sess = getattr(request, "session", None) or {}
    uid = sess.get("user_id")
    if not uid:
        raise HTTPException(401, "not authenticated")
    user = users.get_by_id(uid)
    if not user:
        # The session points at a deleted user; force re-login.
        sess.clear()
        raise HTTPException(401, "user no longer exists")
    if user.get("disabled"):
        sess.clear()
        raise HTTPException(401, "此帳號已停用")
    return user


def is_admin(user: dict | None) -> bool:
    return bool(user) and user.get("role") == "admin" and not user.get("disabled")


def require_admin(user: dict = Depends(current_user)) -> dict:
    if not is_admin(user):
        raise HTTPException(403, ADMIN_REQUIRED)
    return user


def check_admin(user: dict | None) -> None:
    """For handlers that receive the user some other way (capture tokens)."""
    if not is_admin(user):
        raise HTTPException(403, ADMIN_REQUIRED)


def can_manage_job(user: dict | None, owner: str | None) -> bool:
    """Admins manage any job; others only their own. Jobs recorded before
    v10.117 have no owner and stay manageable by any signed-in user."""
    if is_admin(user):
        return True
    owner = (owner or "").strip()
    return not owner or owner == (user or {}).get("username")


def check_job_owner(user: dict | None, owner: str | None) -> None:
    if not can_manage_job(user, owner):
        raise HTTPException(403, f"只有送出者（{owner}）或管理者可以終止這個工作")
