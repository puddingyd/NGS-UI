"""Host information and per-host location settings.

  GET  /api/host                   which server this process runs on, the tertiary
                                   output root and storage warnings (login: paths)
  GET  /api/host/settings          platform reference / Nextflow work root of every host
  PUT  /api/host/settings          save them (applies without a restart; admin only)
  POST /api/host/settings/check    check one host's locations (only this machine's)
"""
from __future__ import annotations

from fastapi import APIRouter, Body, Depends, HTTPException

from ..auth import current_user, require_admin
from ..services import host_info, host_settings

router = APIRouter(prefix="/api/host", tags=["host"])


@router.get("")
def get_host(user: dict = Depends(current_user)):
    return host_info.summary()


@router.get("/settings")
def get_settings(user: dict = Depends(current_user)):
    return host_settings.view()


@router.put("/settings")
def put_settings(payload: dict = Body(...), user: dict = Depends(require_admin)):
    try:
        return host_settings.save(payload.get("hosts") or [], user=str(user.get("username") or ""),
                                  revision=int(payload.get("revision") or 0))
    except host_settings.Conflict as exc:
        raise HTTPException(409, str(exc)) from exc
    except host_settings.SettingsError as exc:
        raise HTTPException(400, str(exc)) from exc


@router.post("/settings/check")
def check_settings(payload: dict = Body(...), user: dict = Depends(current_user)):
    return host_settings.check(str(payload.get("name") or ""), str(payload.get("ref_dir") or ""),
                               str(payload.get("nf_work_root") or ""))
