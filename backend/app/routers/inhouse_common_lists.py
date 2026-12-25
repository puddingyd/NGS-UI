"""Manual 院內常見 lists (v10.145; WES／WGS split v10.146): 院內常見清單 and
真實致病變異清單, each kept separately for WES and WGS cases.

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


@router.get("/membership")
def get_membership(variant_id: str, _user: dict = Depends(current_user)):
    """Which lists and assays a variant is on: {key, common: [seqs], keep: [seqs]}."""
    try:
        key = inhouse_common_lists.normalize_key(variant_id)
    except ValueError as exc:
        raise HTTPException(400, str(exc))
    found = inhouse_common_lists.membership(key) or {}
    return {"key": key, **{name: sorted(found.get(name, {})) for name in inhouse_common_lists.LISTS},
            "labels": inhouse_common_lists.LIST_LABEL}


@router.post("/{name}")
def add_variant(name: str, payload: dict, me: dict = Depends(require_admin)):
    payload = payload or {}
    try:
        out = inhouse_common_lists.add(
            name, payload.get("variant_id"), user=me["username"], seqs=payload.get("seq") or "",
            note=payload.get("note") or "", gene=payload.get("gene") or "", hgvs=payload.get("hgvs") or "")
    except ValueError as exc:
        raise HTTPException(400, str(exc))
    admin_audit.record("inhouse_common_list_add", me, list=name, key=out["key"], seqs=out["seqs"],
                       moved_from=(out.get("event") or {}).get("moved_from"))
    return {**out, **inhouse_common_lists.view()}


@router.delete("/{name}/{variant_id}")
def remove_variant(name: str, variant_id: str, seq: str = "", me: dict = Depends(require_admin)):
    try:
        out = inhouse_common_lists.remove(name, variant_id, user=me["username"], seqs=seq)
    except ValueError as exc:
        raise HTTPException(400, str(exc))
    except KeyError:
        raise HTTPException(404, "這個變異不在清單內")
    admin_audit.record("inhouse_common_list_remove", me, list=name, key=out["key"], seqs=out["seqs"])
    return {**out, **inhouse_common_lists.view()}
