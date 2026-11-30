"""Host information for the frontend.

  GET /api/host   which server (dgm/dgx) this process runs on, the tertiary
                  output root and storage warnings (login required: paths)
"""
from __future__ import annotations

from fastapi import APIRouter, Depends

from ..auth import current_user
from ..services import host_info

router = APIRouter(prefix="/api/host", tags=["host"])


@router.get("")
def get_host(user: dict = Depends(current_user)):
    return host_info.summary()
