"""Account management for administrators (v10.117).

Shown inside the 設定 dialog. Every route needs the admin role; an
administrator cannot change their own role, disable or delete themselves,
and the last active administrator cannot be removed.
"""
from __future__ import annotations

from fastapi import APIRouter, Depends, HTTPException

from ..auth import require_admin
from ..services import admin_audit, users

router = APIRouter(prefix="/api/admin", tags=["admin"])


def _target(user_id: int) -> dict:
    target = users.get_by_id(user_id)
    if not target:
        raise HTTPException(404, "找不到這個帳號")
    return target


def _not_self(me: dict, target: dict, what: str) -> None:
    if me["id"] == target["id"]:
        raise HTTPException(400, f"不能{what}自己的帳號")


@router.get("/users")
def list_users(me: dict = Depends(require_admin)):
    return {"users": users.list_users(), "me": me["id"], "roles": list(users.ROLES)}


@router.put("/users/{user_id}")
def update_user(user_id: int, payload: dict, me: dict = Depends(require_admin)):
    payload = payload or {}
    role = payload.get("role")
    disabled = payload.get("disabled")
    if role is None and disabled is None:
        raise HTTPException(400, "沒有要修改的項目")
    if disabled is not None and not isinstance(disabled, bool):
        raise HTTPException(400, "disabled 必須是布林值")
    target = _target(user_id)
    _not_self(me, target, "修改")
    try:
        updated = users.update_user(user_id, role=role, disabled=disabled)
    except KeyError:
        raise HTTPException(404, "找不到這個帳號")
    except users.LastAdminError as exc:
        raise HTTPException(409, str(exc))
    except ValueError as exc:
        raise HTTPException(400, str(exc))
    admin_audit.record("user_update", me, user=target["username"],
                       before={"role": target["role"], "disabled": target["disabled"]},
                       after={"role": updated["role"], "disabled": updated["disabled"]})
    return {"user": updated}


@router.post("/users/{user_id}/password")
def reset_password(user_id: int, payload: dict, me: dict = Depends(require_admin)):
    password = str((payload or {}).get("password") or "")
    target = _target(user_id)
    try:
        users.set_password(user_id, password)
    except KeyError:
        raise HTTPException(404, "找不到這個帳號")
    except ValueError as exc:
        raise HTTPException(400, str(exc))
    admin_audit.record("user_password_reset", me, user=target["username"])
    return {"ok": True}


@router.delete("/users/{user_id}")
def delete_user(user_id: int, me: dict = Depends(require_admin)):
    target = _target(user_id)
    _not_self(me, target, "刪除")
    try:
        users.delete_user(user_id)
    except KeyError:
        raise HTTPException(404, "找不到這個帳號")
    except users.LastAdminError as exc:
        raise HTTPException(409, str(exc))
    admin_audit.record("user_delete", me, user=target["username"],
                       name=target.get("display_name") or "", role=target["role"])
    return {"ok": True}


@router.get("/audit")
def audit(limit: int = 100, me: dict = Depends(require_admin)):
    return {"entries": admin_audit.recent(max(1, min(int(limit), 500)))}
