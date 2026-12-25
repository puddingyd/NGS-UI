"""待分析清單 (secondary / tertiary) and duplicate secondary folders."""
from __future__ import annotations

import asyncio

from fastapi import APIRouter, Depends, HTTPException
from pydantic import BaseModel

from ..auth import current_user, require_admin
from ..services import analysis_queue

router = APIRouter(prefix="/api/analysis-queue", tags=["analysis-queue"],
                   dependencies=[Depends(current_user)])


@router.get("")
async def queue():
    data = analysis_queue.load()
    if data is None:
        try:
            data = await asyncio.to_thread(analysis_queue.refresh)
        except OSError as exc:
            raise HTTPException(503, f"待分析清單讀取失敗：{exc}")
    elif analysis_queue.stale(data):
        analysis_queue.refresh_in_background()
    return await asyncio.to_thread(analysis_queue.view, data)


@router.post("/refresh")
async def refresh():
    try:
        data = await asyncio.to_thread(analysis_queue.refresh)
    except OSError as exc:
        raise HTTPException(503, f"待分析清單更新失敗：{exc}")
    return await asyncio.to_thread(analysis_queue.view, data)


class DeleteRequest(BaseModel):
    paths: list[str]


@router.post("/duplicates/command")
def duplicate_delete_command(body: DeleteRequest, user: dict = Depends(require_admin)):
    try:
        return analysis_queue.delete_command(body.paths)
    except analysis_queue.DeleteRefused as exc:
        raise HTTPException(400, str(exc))
