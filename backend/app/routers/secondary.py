"""HTTP endpoints for secondary-analysis FASTQ samplesheet preparation."""
from __future__ import annotations

import asyncio
import logging
import time

from fastapi import APIRouter, BackgroundTasks, Body, Depends, HTTPException

from ..auth import current_user, require_admin
from ..services import secondary_analysis, file_index

log = logging.getLogger(__name__)

router = APIRouter(
    prefix="/api/secondary",
    tags=["secondary"],
    dependencies=[Depends(current_user)],
)


def _meta(idx: dict | None) -> dict:
    if not idx:
        return {
            "updated_at": None,
            "wes_count": 0,
            "wgs_count": 0,
            "wgs_lane_count": 0,
            "scan_duration_sec": None,
            "stale": True,
        }
    return {
        "updated_at": idx.get("updated_at"),
        "wes_count": len(idx.get("wes", [])),
        "wgs_count": len(idx.get("wgs", [])),
        "wgs_lane_count": sum(int(row.get("lane_count") or 1) for row in idx.get("wgs", [])),
        "scan_duration_sec": idx.get("scan_duration_sec"),
        "stale": secondary_analysis.index_is_stale(idx),
    }


@router.get("/fastqs")
async def get_fastqs(background: BackgroundTasks):
    """Return the cached FASTQ index maintained daily at 02:00.

    Missing indexes are still created synchronously, and stale indexes
    retain the existing background-refresh fallback.
    """
    idx = secondary_analysis.load_index()
    if idx is None:
        idx = await asyncio.to_thread(secondary_analysis.refresh_index)
    elif secondary_analysis.index_is_stale(idx):
        background.add_task(secondary_analysis.refresh_index)
    return {
        "meta": _meta(idx),
        "wes": idx.get("wes", []),
        "wgs": idx.get("wgs", []),
    }


@router.post("/index/refresh")
async def post_refresh_index():
    try:
        views = await asyncio.to_thread(file_index.refresh, force=True, requested_at_ns=time.time_ns())
    except (OSError, ValueError) as exc:
        raise HTTPException(503, str(exc))
    idx = views["secondary"]
    return {
        "meta": _meta(idx),
        "wes": idx.get("wes", []),
        "wgs": idx.get("wgs", []),
    }


@router.get("/nf-work/cleanup-command")
def get_cleanup_nf_work_command(user: dict = Depends(require_admin)):
    try:
        return secondary_analysis.cleanup_nf_work_command()
    except ValueError as e:
        raise HTTPException(400, str(e))


@router.post("/samplesheet")
def post_samplesheet(payload: dict = Body(...)):
    seq_type = (payload.get("seq_type") or "").strip()
    batch_name = (payload.get("batch_name") or "").strip()
    samples = payload.get("samples")
    if not isinstance(samples, list) or not samples:
        raise HTTPException(400, "samples must be a non-empty list")
    try:
        return secondary_analysis.create_samplesheet(seq_type, samples, batch_name=batch_name)
    except FileNotFoundError as e:
        raise HTTPException(404, str(e))
    except ValueError as e:
        raise HTTPException(400, str(e))
    except OSError as e:
        raise HTTPException(500, f"建立 samplesheet 失敗：{e}")


@router.get("/launch-status")
def get_launch_status():
    """Whether this host's page can start a batch itself (DGX)."""
    return secondary_analysis.launch_status()


@router.post("/launch")
def post_launch(payload: dict = Body(...), user=Depends(current_user)):
    batch = payload.get("batch_name") or ""
    try:
        return secondary_analysis.launch(
            batch, payload.get("seq_type") or "", user=_username(user))
    except secondary_analysis.LaunchConflict as e:
        code, detail = 409, str(e)
    except FileNotFoundError as e:
        code, detail = 404, str(e)
    except ValueError as e:
        code, detail = 400, str(e)
    except (OSError, RuntimeError) as e:
        code, detail = 500, f"啟動二級分析失敗：{e}"
    log.warning("secondary launch %s refused (%s): %s", batch, code, detail)
    raise HTTPException(code, detail)


@router.get("/launches")
def get_launches():
    """Recent batches started from the web page (newest first)."""
    return {"items": secondary_analysis.recent_launches()}


@router.get("/launches/active")
def get_active_launches():
    """Running batches (and finished ones whose tmux is still open) for the topbar."""
    return {"items": secondary_analysis.active_launches()}


@router.post("/launches/{batch_name}/close")
def post_close_launch(batch_name: str, user=Depends(current_user)):
    """End the tmux session of a finished batch (「完成 (結束 tmux)」)."""
    try:
        return secondary_analysis.close_launch(batch_name, user=_username(user))
    except secondary_analysis.LaunchConflict as e:
        code, detail = 409, str(e)
    except FileNotFoundError as e:
        code, detail = 404, str(e)
    except ValueError as e:
        code, detail = 400, str(e)
    except (OSError, RuntimeError) as e:
        code, detail = 500, f"關閉 tmux 失敗：{e}"
    log.warning("secondary close %s refused (%s): %s", batch_name, code, detail)
    raise HTTPException(code, detail)


@router.post("/launches/{batch_name}/resume")
def post_resume_launch(batch_name: str, user=Depends(current_user)):
    """Run a failed batch again with the same samples (Nextflow -resume)."""
    try:
        return secondary_analysis.resume_launch(batch_name, user=_username(user))
    except secondary_analysis.LaunchConflict as e:
        code, detail = 409, str(e)
    except FileNotFoundError as e:
        code, detail = 404, str(e)
    except ValueError as e:
        code, detail = 400, str(e)
    except (OSError, RuntimeError) as e:
        code, detail = 500, f"resume 失敗：{e}"
    log.warning("secondary resume %s refused (%s): %s", batch_name, code, detail)
    raise HTTPException(code, detail)


@router.get("/launches/{batch_name}/log")
def get_launch_log(batch_name: str):
    try:
        return secondary_analysis.launch_log(batch_name)
    except FileNotFoundError as e:
        raise HTTPException(404, str(e))
    except ValueError as e:
        raise HTTPException(400, str(e))


def _username(user) -> str:
    if isinstance(user, dict):
        return str(user.get("username") or "")
    return str(getattr(user, "username", "") or "")
