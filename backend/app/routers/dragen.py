"""HTTP endpoints for the 三級分析 flow.

  GET  /api/dragen/vcfs            cached index of DRAGEN + in-house VCFs
  POST /api/dragen/index/refresh   rescan both root sets, persist
  POST /api/dragen/jobs            spawn a worker; returns job_id
  GET  /api/dragen/jobs            list known jobs (for topbar status)
  GET  /api/dragen/jobs/{jid}      state + log tail for one job
  POST /api/dragen/jobs/{jid}/cancel
  POST /api/dragen/nf-work/cleanup
  GET  /api/dragen/litvar2
  POST /api/dragen/litvar2/update
  GET  /api/dragen/outputs         list pipeline output sample directories
  GET  /api/dragen/outputs/{sid}/log
  GET  /api/dragen/outputs/{sid}/nextflow-log
  DELETE /api/dragen/outputs/{sid}
"""
from __future__ import annotations

import asyncio
import time

from fastapi import APIRouter, BackgroundTasks, Body, Depends, HTTPException
from fastapi.responses import FileResponse, Response

from .. import config
from ..auth import check_job_owner, current_user, require_admin
from ..services import admin_audit, dragen_jobs, litvar2_jobs, file_index, job_host

router = APIRouter(
    prefix="/api/dragen",
    tags=["dragen"],
    dependencies=[Depends(current_user)],
)


def _meta(idx: dict | None) -> dict:
    if not idx:
        return {
            "updated_at": None,
            "dragen_count": 0,
            "inhouse_count": 0,
            "scan_duration_sec": None,
            "stale": True,
        }
    return {
        "updated_at":        idx.get("updated_at"),
        "dragen_count":      len(idx.get("dragen", [])),
        "inhouse_count":     len(idx.get("inhouse", [])),
        "scan_duration_sec": idx.get("scan_duration_sec"),
        "stale":             dragen_jobs.index_is_stale(idx),
    }


@router.get("/vcfs")
async def get_pipeline_vcfs(background: BackgroundTasks):
    """Return the cached index of DRAGEN + in-house VCFs.

    A production systemd timer refreshes the index daily at 02:00
    Asia/Taipei. The first call (no file yet) still builds it
    synchronously, while stale calls keep the old index responsive and
    schedule a fallback background refresh.
    """
    idx = dragen_jobs.load_index()
    if idx is None:
        # Cold start: scan synchronously so the user sees data on the
        # very first 三級分析 click. Bounded by find(1) speed.
        idx = await asyncio.to_thread(dragen_jobs.refresh_index)
    elif dragen_jobs.index_is_stale(idx):
        background.add_task(dragen_jobs.refresh_index)
    return {
        "meta":    _meta(idx),
        "dragen":  idx.get("dragen", []),
        "inhouse": idx.get("inhouse", []),
    }


@router.post("/index/refresh")
async def post_refresh_index():
    """Force a rescan now (manual 🔄 button). Synchronous; returns new meta."""
    try:
        views = await asyncio.to_thread(file_index.refresh, force=True, requested_at_ns=time.time_ns())
    except (OSError, ValueError) as exc:
        raise HTTPException(503, str(exc))
    idx = views["tertiary"]
    return {
        "meta":    _meta(idx),
        "dragen":  idx.get("dragen", []),
        "inhouse": idx.get("inhouse", []),
    }


@router.get("/litvar2")
def get_litvar2_status():
    """Return local bulk/index version plus any active updater state."""
    return {**litvar2_jobs.status(), "offline": config.HOST_OFFLINE}


@router.post("/litvar2/update")
def post_litvar2_update(user: dict = Depends(require_admin)):
    """Start an atomic local bulk download/index rebuild in the background."""
    if config.HOST_OFFLINE:
        raise HTTPException(409, job_host.offline_message("更新 LitVar2"))
    try:
        return litvar2_jobs.start_background_update()
    except OSError as exc:
        raise HTTPException(500, f"LitVar2 更新無法啟動：{exc}") from exc


@router.post("/jobs")
def post_dragen_job(payload: dict = Body(...), user: dict = Depends(current_user)):
    """Spawn a pipeline worker.

    Body:
      mode:           "dragen" (default) | "inhouse"
      vcf_path:       path to the SNV/Indel VCF (the anchor)
      sample_id:      e.g. VAL-58-dragen / VAL-31-inhouse
      source_sample_id: original sequencing sample ID from the VCF index
      seq_type:       "WES" | "WGS" (mainly for in-house; DRAGEN defaults WGS)
      with_research_only: bool (default false; legacy with_extra_vep accepted)
      with_pgx:       bool (default true; false adds --run_pgx false)
      mito_vcf:       in-house: mito VCF       (ignored for dragen)
      samples:        optional batch list of the same fields; all rows must
                      share one mode/pipeline_type.
    """
    samples = payload.get("samples")
    mode = (payload.get("mode") or "dragen").strip()
    vcf  = (payload.get("vcf_path") or "").strip()
    sid  = (payload.get("sample_id") or "").strip()
    source_sid = (payload.get("source_sample_id") or "").strip()
    seq_type = (payload.get("seq_type") or "").strip()
    with_research_only = bool(
        payload.get("with_research_only", payload.get("with_extra_vep", False))
    )
    with_pgx = bool(payload.get("with_pgx", True))
    mito_vcf = (payload.get("mito_vcf") or "").strip()
    if samples is not None:
        if not isinstance(samples, list) or not samples:
            raise HTTPException(400, "samples must be a non-empty list")
    elif not vcf:
        raise HTTPException(400, "vcf_path required")
    if samples is None and not sid:
        raise HTTPException(400, "sample_id required")
    try:
        job_id = dragen_jobs.start_job(
            vcf, sid,
            source_sample_id=source_sid,
            mode=mode,
            seq_type=seq_type,
            with_research_only=with_research_only,
            with_pgx=with_pgx,
            with_prs=bool(payload.get("with_prs", False)),
            mito_vcf=mito_vcf,
            samples=samples,
            requested_by=str(user.get("username") or ""),
        )
    except FileNotFoundError as e:
        raise HTTPException(404, str(e))
    except ValueError as e:
        raise HTTPException(400, str(e))
    except RuntimeError as e:
        raise HTTPException(409, str(e))
    return {"job_id": job_id}


@router.get("/jobs")
def get_dragen_jobs():
    """Recent jobs for the topbar status / modal listing."""
    here = job_host.current()
    return [{**job, "this_host": here} for job in dragen_jobs.list_jobs()]


@router.get("/jobs/{job_id}")
def get_dragen_job(job_id: str):
    state = dragen_jobs.reconcile_job_state(job_id)
    if state is None:
        raise HTTPException(404, f"job not found: {job_id}")
    state = dict(state)
    state["running"]  = dragen_jobs.is_running(job_id)
    state['prs_children'] = dragen_jobs.prs_followup(state)
    state['prs_active'] = any(c.get('status') in ('queued', 'running', 'cancelling') for c in state['prs_children'])
    state["log_tail"] = dragen_jobs.tail_log(job_id, n=80) + dragen_jobs.prs_followup_log(state, state['prs_children'])
    state['postprocessing_log_available'] = (dragen_jobs._job_dir(job_id)/'postprocessing.log').is_file()
    state["cancel_requested"] = dragen_jobs.cancel_requested(job_id)
    state["this_host"] = job_host.current()
    return state


@router.get('/jobs/{job_id}/postprocessing-log')
def download_postprocessing_log(job_id: str):
    try:
        path = dragen_jobs.postprocessing_log_path(job_id)
        # Snapshot the bytes: the worker can still be appending to this file.
        return Response(path.read_bytes(), media_type='text/plain; charset=utf-8',
                        headers={'Content-Disposition': f'attachment; filename="{job_id}.postprocessing.log"'})
    except ValueError as exc:
        raise HTTPException(400, str(exc)) from exc
    except FileNotFoundError as exc:
        raise HTTPException(404, str(exc)) from exc


@router.post("/jobs/{job_id}/cancel")
def cancel_dragen_job(job_id: str, user: dict = Depends(current_user)):
    state = dragen_jobs.load_state(job_id)
    if state is None:
        raise HTTPException(404, f"job not found: {job_id}")
    if state.get("state") in ("done", "failed", "cancelled"):
        state = dict(state)
        state["running"] = False
        return state
    check_job_owner(user, state.get("requested_by"))
    cancelled = dragen_jobs.cancel_job(job_id, user=str(user.get("username") or ""))
    if not cancelled:
        raise HTTPException(409, f"job is not running: {job_id}")
    state = dragen_jobs.load_state(job_id) or {}
    state = dict(state)
    state["running"] = dragen_jobs.is_running(job_id)
    state["log_tail"] = dragen_jobs.tail_log(job_id, n=80)
    state["cancel_requested"] = dragen_jobs.cancel_requested(job_id)
    state["this_host"] = job_host.current()
    return state


@router.post("/nf-work/cleanup")
async def cleanup_nf_work(user: dict = Depends(require_admin)):
    try:
        return await asyncio.to_thread(dragen_jobs.cleanup_nf_work)
    except ValueError as e:
        raise HTTPException(400, str(e))
    except RuntimeError as e:
        raise HTTPException(409, str(e))
    except OSError as e:
        raise HTTPException(500, f"清理失敗：{e}")


@router.get("/outputs")
def get_pipeline_outputs():
    return dragen_jobs.list_pipeline_outputs()


@router.get("/outputs/{sample_id}/log")
def get_pipeline_output_log(sample_id: str):
    try:
        return dragen_jobs.get_pipeline_output_log(sample_id)
    except ValueError as e:
        raise HTTPException(400, str(e))
    except FileNotFoundError as e:
        raise HTTPException(404, str(e))


@router.get("/outputs/{sample_id}/nextflow-log")
def download_pipeline_nextflow_log(sample_id: str):
    try:
        path, filename = dragen_jobs.get_pipeline_nextflow_log(sample_id)
        return FileResponse(
            path,
            media_type="text/plain; charset=utf-8",
            filename=filename,
        )
    except ValueError as e:
        raise HTTPException(400, str(e))
    except FileNotFoundError as e:
        raise HTTPException(404, str(e))


@router.delete("/outputs/{sample_id}")
def delete_pipeline_output(sample_id: str, user: dict = Depends(require_admin)):
    try:
        result = dragen_jobs.delete_pipeline_output(sample_id)
        admin_audit.record("tertiary_output_delete", user, sample=sample_id)
        return result
    except ValueError as e:
        raise HTTPException(400, str(e))
    except FileNotFoundError as e:
        raise HTTPException(404, str(e))
    except RuntimeError as e:
        raise HTTPException(409, str(e))
    except OSError as e:
        raise HTTPException(500, f"刪除失敗：{e}")
