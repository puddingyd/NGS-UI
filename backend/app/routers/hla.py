"""HLA card: stored result, state and the "run HLA" background job."""
from fastapi import APIRouter, Depends, HTTPException

from ..auth import check_job_owner, current_user
from ..services import hla
from .somatic import check_sample

router = APIRouter(prefix="/api/samples/{sample_id}/hla", tags=["hla"],
                   dependencies=[Depends(current_user)])


def _job(sample_id: str, run_id: str) -> dict:
    check_sample(sample_id)
    try:
        job = hla.read_job(run_id)
    except ValueError as exc:
        raise HTTPException(400, str(exc)) from exc
    if job.get("sample_id") != sample_id:
        raise HTTPException(404, "找不到分析工作")
    return job


@router.get("")
def status(sample_id: str):
    check_sample(sample_id)
    return hla.status(sample_id)


@router.post("/jobs")
def create(sample_id: str, user=Depends(current_user)):
    check_sample(sample_id)
    try:
        hla.start(sample_id, user.get("username", ""))
    except (ValueError, OSError) as exc:
        raise HTTPException(400, str(exc)) from exc
    return hla.status(sample_id)


@router.get("/jobs/{run_id}/log")
def log(sample_id: str, run_id: str):
    _job(sample_id, run_id)
    path = hla.job_dir(run_id) / "log.txt"
    text = ""
    if path.is_file():
        with path.open("rb") as handle:
            handle.seek(max(0, path.stat().st_size - 64000))
            text = handle.read().decode("utf-8", errors="replace")
    return {"log": text}


@router.post("/jobs/{run_id}/cancel")
def cancel(sample_id: str, run_id: str, user=Depends(current_user)):
    with hla.submission_lock():
        job = _job(sample_id, run_id)
        if job.get("status") not in hla.ACTIVE:
            raise HTTPException(409, "此工作已結束")
        check_job_owner(user, job.get("requested_by"))
        hla.request_cancel(sample_id, run_id)
    return hla.status(sample_id)
