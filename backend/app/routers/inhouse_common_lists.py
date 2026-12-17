"""Manual 院內常見 lists (v10.145): 院內常見清單 and 不扣分清單.

Anyone signed in may read them (the card menu shows where a variant is);
only administrators may change them.
"""
from __future__ import annotations

from fastapi import APIRouter, Depends, HTTPException

from ..auth import current_user, require_admin
from ..services import admin_audit, inhouse_common_lists

router = APIRouter(prefix="/api/inhouse-common-lists", tags=["inhouse-common"])


@router.get("")
def get_lists(_user: dict = Depends(current_user)):
    return inhouse_common_lists.view()


@router.post("/{name}")
def add_variant(name: str, payload: dict, me: dict = Depends(require_admin)):
    payload = payload or {}
    try:
        out = inhouse_common_lists.add(
            name, payload.get("variant_id"), user=me["username"], note=payload.get("note") or "",
            gene=payload.get("gene") or "", hgvs=payload.get("hgvs") or "")
    except ValueError as exc:
        raise HTTPException(400, str(exc))
    admin_audit.record("inhouse_common_list_add", me, list=name, key=out["key"],
                       moved_from=(out.get("event") or {}).get("moved_from"))
    return {**out, **inhouse_common_lists.view()}


@router.delete("/{name}/{variant_id}")
def remove_variant(name: str, variant_id: str, me: dict = Depends(require_admin)):
    try:
        out = inhouse_common_lists.remove(name, variant_id, user=me["username"])
    except ValueError as exc:
        raise HTTPException(400, str(exc))
    except KeyError:
        raise HTTPException(404, "這個變異不在清單內")
    admin_audit.record("inhouse_common_list_remove", me, list=name, key=out["key"])
    return {**out, **inhouse_common_lists.view()}
