"""DRAGEN pipeline job management.

State lives under TERTIARY_JOBS_DIR/{job_id}/:
    state.json     job metadata + current step (atomically rewritten)
    log.txt        combined stdout/stderr from the chain
    .nextflow.log  immutable snapshot of this job's Nextflow run log
    pid            spawned worker PID (for `is_running` check)

Jobs are spawned via subprocess.Popen with start_new_session=True and
the production systemd unit uses KillMode=process so tertiary workers
survive a uvicorn reload / restart; we never wait on them inside the
request handler. The frontend polls /api/dragen/jobs/{id} every few
seconds.
"""
from __future__ import annotations

import json
import os
import re
import shutil
import signal
import sys
import subprocess
import time
import uuid
from datetime import datetime, timedelta, timezone
from pathlib import Path

from .. import config, default_paths
from ..config import (DRAGEN_VCF_ROOTS, INHOUSE_VCF_ROOTS,
                       LEGACY_DRAGEN_JOBS_DIR, TERTIARY_JOBS_DIR,
                       PIPELINE_VCF_INDEX_PATH,
                       PIPELINE_VCF_INDEX_TTL_HOURS, PIPELINE_OUT_ROOT,
                       LEGACY_PIPELINE_OUT_ROOT, REPO_ROOT)
from . import sample_layout, nextflow_work, category_store, job_host, finished_jobs

def __getattr__(name):
    # Host-specific Nextflow work root, resolved on each access (settings page).
    if name == "TERTIARY_NF_WORK_ROOT":
        return config.TERTIARY_NF_WORK_ROOT
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def _nf_work_root() -> Path:
    value = globals().get("TERTIARY_NF_WORK_ROOT")
    return Path(value if value is not None else config.TERTIARY_NF_WORK_ROOT)


# Final pipeline steps, in order — the worker writes the current one
# into state.json so the UI can show progress.
PIPELINE_STEPS = [
    "queued",
    "detect-pipeline-output",
    "samplesheet",
    "stage",  # legacy fallback only
    "waiting-nextflow-cache",
    "nextflow",
    "prepare-postprocessing",
    "post-processing",
    "promote-output",
    "done",
]
_SAMPLE_ID_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]{0,127}$")


TAIPEI_TZ = timezone(timedelta(hours=8))


def _now() -> str:
    return datetime.now(TAIPEI_TZ).strftime("%Y-%m-%d %H:%M:%S")


def _validate_sample_id(sample_id: str) -> str:
    if not _SAMPLE_ID_RE.match(sample_id or ""):
        raise ValueError(
            "sample_id must match [A-Za-z0-9][A-Za-z0-9._-]{0,127}"
        )
    return sample_id


def _default_ui_sample_id(sample_id: str, mode: str) -> str:
    """Normalize UI/output sample IDs for new tertiary jobs."""
    sid = (sample_id or "").strip()
    if mode == "dragen":
        return sid if sid.lower().endswith("-dragen") else f"{sid}-dragen"
    if mode == "inhouse":
        sid_l = sid.lower()
        if sid_l.endswith("-nckuh") or sid_l.endswith("-inhouse"):
            return sid
        return f"{sid}-nckuh"
    return sid


def infer_source_sample_id(vcf: Path, mode: str) -> str:
    """Return the sequencing sample ID encoded in the selected VCF name."""
    name = vcf.name
    suffix = (".ensemble.fixed.vcf.gz" if mode == "inhouse"
              else ".hard-filtered.vcf.gz")
    sid = name.removesuffix(suffix)
    return _validate_sample_id(sid)


# ── VCF discovery ──────────────────────────────────────────────────

_DRAGEN_VCF_GLOBS = [
    # The only layout we care about now: <root>/<run>/vcf.gz/*hard-
    # filtered.vcf.gz. Restricting to this one pattern keeps the index
    # tight (no random *.hard-filtered.vcf.gz dropped one level up).
    "*/vcf.gz/*hard-filtered.vcf.gz",
]
_SUFFIX_RE = re.compile(r"\.hard-filtered\.vcf\.gz$", re.IGNORECASE)


def list_dragen_vcfs(*, paths=None) -> list[dict]:
    """Scan every configured DRAGEN_VCF_ROOTS for hard-filtered VCFs.

    Returns most-recent-first rows containing path, sample_id, run,
    input_dir/batch_dir, size, and mtime.
    `sample_id` is the basename minus the `.hard-filtered.vcf.gz`
    suffix; `run` is the closest parent directory that looks like a
    sequencing-run folder (basename of the dirname containing
    `vcf.gz/` if any, else the immediate parent).
    """
    seen: set[str] = set()
    out: list[dict] = []
    for root in DRAGEN_VCF_ROOTS:
        if not root.exists():
            continue
        for pat in _DRAGEN_VCF_GLOBS:
            candidates = root.glob(pat) if paths is None else (
                p for p in paths if p.parent.name == "vcf.gz"
                and p.parent.parent.parent == root.resolve()
                and p.name.endswith("hard-filtered.vcf.gz")
            )
            for p in candidates:
                if not p.is_file():
                    continue
                sp = str(p)
                if sp in seen:
                    continue
                seen.add(sp)
                sid = _SUFFIX_RE.sub("", p.name)
                # Locate the run folder: e.g. /datalake/Novaseq/20260428_LH00873/vcf.gz/sample.vcf.gz
                # → run = "20260428_LH00873"
                run = ""
                for parent in p.parents:
                    if parent == root:
                        break
                    if parent.name == "vcf.gz":
                        continue
                    run = parent.name
                    break
                input_dir = str(p.parent.parent if p.parent.name == "vcf.gz" else p.parent)
                try:
                    st = p.stat()
                except OSError:
                    continue
                out.append({
                    "path": sp,
                    "sample_id": sid,
                    "run": run,
                    "input_dir": input_dir,
                    "batch_dir": input_dir,
                    "size": st.st_size,
                    "mtime": st.st_mtime,
                })
    out.sort(key=lambda r: r["mtime"], reverse=True)
    return out


_INHOUSE_SNV_REL = "04_snv_indel"
_INHOUSE_SUFFIX_RE = re.compile(r"\.ensemble\.fixed\.vcf\.gz$", re.IGNORECASE)
_INHOUSE_WGS_SIZE_THRESHOLD = 100 * 1024 * 1024


def _find_inhouse_snv_vcfs(root: Path) -> list[Path]:
    """find(1) is 10-30x faster than pathlib.rglob across the datalake.

    We only care about the SNV anchor; siblings are derived from its
    path. Falls back to Python glob if `find` is missing.
    """
    if not root.is_dir():
        return []
    try:
        proc = subprocess.run(
            ["find", str(root), "-type", "f",
             "-path", f"*/{_INHOUSE_SNV_REL}/*.ensemble.fixed.vcf.gz"],
            check=False, capture_output=True, text=True,
        )
        if proc.returncode == 0:
            return [Path(line) for line in proc.stdout.splitlines() if line]
    except OSError:
        pass
    return list(root.glob(f"**/{_INHOUSE_SNV_REL}/*.ensemble.fixed.vcf.gz"))


def _infer_seq_type_from_size(size: int | None, *, default: str = "WES") -> str:
    """Use the agreed UI heuristic: in-house VCF >=100 MB defaults to WGS."""
    if size is not None and size >= _INHOUSE_WGS_SIZE_THRESHOLD:
        return "WGS"
    return default


def _normalize_seq_type(value: str | None, *, default: str) -> str:
    v = (value or "").strip().upper()
    if v in {"WES", "WGS"}:
        return v
    return default


def list_inhouse_vcfs(*, paths=None) -> list[dict]:
    """Scan INHOUSE_VCF_ROOTS for in-house ensemble Nextflow outputs.

    Anchor on the SNV/Indel VCF, then discover three siblings under the
    sample dir. `run` is the parent-of-sample-dir basename (often a
    batch / study id), while `batch_dir` is that absolute parent path
    for collision-safe UI grouping. Returns most-recent-first.
    """
    seen: set[str] = set()
    out: list[dict] = []
    for root in INHOUSE_VCF_ROOTS:
        candidates = _find_inhouse_snv_vcfs(root) if paths is None else (
            p for p in paths if p.is_relative_to(root.resolve())
            and p.parent.name == _INHOUSE_SNV_REL and p.name.endswith(".ensemble.fixed.vcf.gz")
        )
        for snv in candidates:
            sp = str(snv)
            if sp in seen or not snv.is_file():
                continue
            seen.add(sp)
            sid = _INHOUSE_SUFFIX_RE.sub("", snv.name)
            # snv = <root>/.../<run>/<SID>/04_snv_indel/<SID>.ensemble.fixed.vcf.gz
            #       parents:  [0]=04_snv_indel  [1]=<SID>  [2]=<run>
            sample_dir = snv.parents[1] if len(snv.parents) >= 2 else snv.parent
            run = snv.parents[2].name if len(snv.parents) >= 3 else ""

            def sib(rel: str) -> str:
                p = sample_dir / rel
                return str(p) if p.is_file() else ""

            mito = sib(f"07_mitochondria/{sid}.mito.vcf.gz")

            try:
                st = snv.stat()
            except OSError:
                continue
            seq_type = _infer_seq_type_from_size(st.st_size)
            out.append({
                "path":        sp,
                "sample_id":   sid,
                "sample_dir":  str(sample_dir),
                "input_dir":   str(sample_dir),
                "batch_dir":   str(sample_dir.parent),
                "run":         run,
                "mito_vcf":    mito,
                "seq_type":    seq_type,
                "seq_type_inferred_by": "size",
                "size":        st.st_size,
                "mtime":       st.st_mtime,
            })
    out.sort(key=lambda r: r["mtime"], reverse=True)
    return out


# ── Pipeline VCF index ─────────────────────────────────────────────

def load_index() -> dict | None:
    from . import file_index
    shared = file_index.load_view("tertiary")
    if shared is not None:
        return shared
    p = PIPELINE_VCF_INDEX_PATH
    if not p.is_file():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))
    except (json.JSONDecodeError, OSError):
        return None


def save_index(idx: dict) -> None:
    p = PIPELINE_VCF_INDEX_PATH
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(idx, ensure_ascii=False, indent=2),
                   encoding="utf-8")
    tmp.replace(p)


def refresh_index() -> dict:
    """Compatibility entry point for the shared file discovery coordinator."""
    from . import file_index
    return file_index.refresh()["tertiary"]


def index_is_stale(idx: dict | None) -> bool:
    # Legacy JSON is displayable while the first shared generation is built.
    if not idx or "generation" not in idx:
        return True
    from . import file_index
    return file_index.stale(idx)


# ── Job state I/O ──────────────────────────────────────────────────

def _job_dir(job_id: str) -> Path:
    current = TERTIARY_JOBS_DIR / job_id
    if current.exists():
        return current
    legacy = LEGACY_DRAGEN_JOBS_DIR / job_id
    return legacy if legacy.exists() else current


def _state_path(job_id: str) -> Path:
    return _job_dir(job_id) / "state.json"


def _log_path(job_id: str) -> Path:
    return _job_dir(job_id) / "log.txt"


def _pid_path(job_id: str) -> Path:
    return _job_dir(job_id) / "pid"


def _nextflow_log_path(job_id: str) -> Path:
    return _job_dir(job_id) / ".nextflow.log"


def load_state(job_id: str) -> dict | None:
    p = _state_path(job_id)
    if not p.is_file():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))
    except json.JSONDecodeError:
        return None


def save_state(job_id: str, state: dict) -> None:
    p = _state_path(job_id)
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(state, ensure_ascii=False, indent=2),
                   encoding="utf-8")
    tmp.replace(p)


def _pid_alive(pid: int) -> bool:
    if pid <= 0:
        return False
    try:
        os.kill(pid, 0)
    except (ProcessLookupError, PermissionError, OSError):
        return False
    # On Linux an exited child can remain as a zombie if the original
    # uvicorn process never waited for it. kill(pid, 0) still succeeds
    # for zombies, but the tertiary worker is no longer doing work.
    stat_path = Path("/proc") / str(pid) / "stat"
    try:
        stat = stat_path.read_text(encoding="utf-8", errors="replace")
        if ") Z" in stat:
            return False
    except OSError:
        pass
    return True


def is_running(job_id: str) -> bool:
    st = load_state(job_id)
    if st is None or st.get("state") in ("done", "failed", "cancelled"):
        return False
    if job_host.foreign(st):
        # Started on the other host: its PID means nothing here.
        return True
    pid_file = _pid_path(job_id)
    if not pid_file.is_file():
        return False
    try:
        pid = int(pid_file.read_text().strip())
    except (ValueError, OSError):
        return False
    return _pid_alive(pid)


def reconcile_job_state(job_id: str) -> dict | None:
    """Return current state, marking orphaned active jobs as failed.

    The browser recovers active tertiary jobs from persisted state.json.
    If the worker process has already exited unexpectedly, leaving
    state=running/queued behind, the UI would otherwise keep showing the
    last progress percentage forever.
    """
    st = load_state(job_id)
    if st is None:
        return None
    if st.get("state") in ("done", "failed", "cancelled"):
        return st
    if st.get("state") not in ("queued", "running"):
        return st
    if is_running(job_id):
        return st

    st = dict(st)
    message = (
        "worker process exited unexpectedly before writing final status; "
        "check the NGS-UI job log and Nextflow work/.nextflow.log for the "
        "last completed process"
    )
    st.update({
        "state": "failed",
        "error": st.get("error") or message,
        "finished_at": st.get("finished_at") or _now(),
    })
    save_state(job_id, st)
    try:
        with _log_path(job_id).open("a", encoding="utf-8") as fh:
            fh.write(f"[job-state] FAILED: {message} [{_now()}]\n")
    except OSError:
        pass
    return st


def tail_log(job_id: str, n: int = 50) -> str:
    p = _log_path(job_id)
    if not p.is_file():
        return ""
    try:
        with p.open("rb") as f:
            try:
                f.seek(-min(p.stat().st_size, 32 * 1024), os.SEEK_END)
            except OSError:
                f.seek(0)
            data = f.read().decode("utf-8", errors="replace")
        lines = data.splitlines()
        return "\n".join(lines[-n:])
    except OSError:
        return ""


def read_log(job_id: str) -> str:
    """Return the complete worker-owned log for explicit log viewing."""
    p = _log_path(job_id)
    if not p.is_file():
        return ""
    try:
        return p.read_text(encoding="utf-8", errors="replace") + prs_followup_log(load_state(job_id) or {})
    except OSError:
        return ""


def prs_followup(job):
    """Read linked PRS state, including historical background jobs."""
    from . import prs_jobs
    children = []
    for sid, submitted in (job.get('prs_jobs') or {}).items():
        current = dict(submitted, sample_id=sid)
        if current.get('job_id'):
            try:
                child = prs_jobs.read_job(current['job_id'])
                if child.get('sample_id') != sid or child.get('parent_job_id') != job.get('job_id'):
                    raise ValueError('PRS 子工作來源不符')
                current.update(prs_jobs.public_job(child))
                if current.get('error') or current.get('warning'):
                    field = 'error' if current.get('error') else 'warning'
                    cause = prs_jobs.failure_message(current['job_id'], current[field])
                    if cause not in current[field]:
                        current[field] += f'；{cause}'
            except (OSError, ValueError, KeyError) as exc:
                current.update(status='unavailable', error=f'無法讀取PRS工作：{exc}')
        children.append(current)
    return children


def prs_followup_log(job, children=None):
    # Integrated runs already log every PRS transition in the parent log.
    # Historical detached runs still need their live follow-up appended.
    if job.get('prs_execution') == 'postprocessing':
        return ''
    from .postprocessing_log import event, timestamped
    children = prs_followup(job) if children is None else children
    lines = []
    for child in children:
        detail = f'job={child.get("job_id", "—")}；{child.get("step") or "未啟動"}'
        lines.append(timestamped(event(child['sample_id'], 'prs', child.get('status', 'unknown'), detail=detail), child.get('updated')))
        if child.get('error') or child.get('warning'):
            lines.append(timestamped(event(child['sample_id'], 'prs', 'error' if child.get('error') else 'warning',
                               detail=child.get('error') or child['warning']), child.get('updated')))
    return '\n\n[PRS 工作目前狀態；詳細Log請至個案PRS頁面查看]\n'+'\n'.join(lines)+'\n' if lines else ''


def postprocessing_log_path(job_id):
    if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_-]{0,127}', job_id):
        raise ValueError('工作識別碼格式不正確')
    path = _job_dir(job_id)/'postprocessing.log'
    if not path.is_file():
        raise FileNotFoundError('此工作尚無獨立後處理工具Log')
    return path


def nextflow_log_signature(launch_dir: Path) -> tuple[int, int, int, int] | None:
    """Return a cheap identity/version signature for the shared launch log."""
    source = Path(launch_dir) / ".nextflow.log"
    try:
        stat = source.stat()
    except OSError:
        return None
    return (stat.st_dev, stat.st_ino, stat.st_mtime_ns, stat.st_size)


def snapshot_nextflow_log(
    job_id: str,
    launch_dir: Path,
    previous_signature: tuple[int, int, int, int] | None,
) -> Path | None:
    """Atomically preserve the current shared launch log for one job.

    The DRAGEN and NCKUH modes each reuse a shared Nextflow launch directory,
    so its live ``.nextflow.log`` belongs to the current lock holder only and
    will be rotated by a later run.  The worker calls this before releasing
    that mode's cache lock.
    """
    source = Path(launch_dir) / ".nextflow.log"
    current_signature = nextflow_log_signature(launch_dir)
    if current_signature is None or current_signature == previous_signature:
        return None
    target = _nextflow_log_path(job_id)
    target.parent.mkdir(parents=True, exist_ok=True)
    temporary = target.with_name(f"{target.name}.tmp")
    try:
        shutil.copyfile(source, temporary)
        temporary.replace(target)
    except OSError:
        temporary.unlink(missing_ok=True)
        raise
    return target


def list_jobs(limit: int = 50) -> list[dict]:
    jobs: list[dict] = []
    seen: set[str] = set()
    for root in (TERTIARY_JOBS_DIR, LEGACY_DRAGEN_JOBS_DIR):
        if not root.is_dir():
            continue
        for child in root.iterdir():
            if (
                not child.is_dir()
                or child.name.startswith((".", "_"))
                or child.name in seen
            ):
                continue
            seen.add(child.name)
            st = reconcile_job_state(child.name)
            if st:
                st = dict(st)
                st["running"] = is_running(child.name)
                if st.get('prs_jobs'):
                    st['prs_active'] = any(c.get('status') in ('queued', 'running', 'cancelling') for c in prs_followup(st))
                jobs.append(st)
    jobs.sort(key=lambda j: j.get("created_at", ""), reverse=True)
    return jobs[:limit]


_FINAL_STATES = ("done", "failed", "cancelled")


def _read_state_file(path: Path) -> dict | None:
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return None
    return value if isinstance(value, dict) else None


def _unfinished_jobs() -> list[dict]:
    """Tertiary job states that are not final, reading each state file once.

    Finished jobs are remembered (`finished_jobs`) and not read again, and this
    path does not write: orphaned jobs are still marked failed by `list_jobs()`
    (the job list the home page polls).
    """
    jobs: list[dict] = []
    seen: set[str] = set()
    for root in (TERTIARY_JOBS_DIR, LEGACY_DRAGEN_JOBS_DIR):
        def read(name, root=root):
            if name in seen:
                return None
            seen.add(name)
            return _read_state_file(root / name / "state.json")
        for name, state in finished_jobs.scan(root, read, lambda st: st.get("state") in _FINAL_STATES):
            jobs.append({"job_id": name, **state})
    return jobs


def active_sample_ids() -> set[str]:
    """Return UI/source sample IDs currently owned by active tertiary jobs."""
    from . import somatic
    from . import prs_jobs
    from . import pgx_reannotation
    active: set[str] = somatic.active_ids() | prs_jobs.active_ids() | pgx_reannotation.active_ids()
    for job in _unfinished_jobs():
        job_id = job.get("job_id", "")
        # Same rule as before: a queued job counts; anything else only while
        # its worker is alive (or it runs on the other host).
        if job.get("state") != "queued" and not (job_id and is_running(job_id)):
            continue
        for sample in _job_samples(job):
            for sid in (sample.get("sample_id"), sample.get("source_sample_id")):
                if sid:
                    active.add(str(sid))
    return active


# ── Finished pipeline output management ───────────────────────────

def _job_samples(job: dict) -> list[dict]:
    samples = job.get("samples")
    if isinstance(samples, list) and samples:
        out = []
        for sample in samples:
            if not isinstance(sample, dict):
                continue
            sample_id = sample.get("sample_id", "")
            source_sample_id = sample.get("source_sample_id", "")
            if sample_id:
                out.append({
                    "sample_id": sample_id,
                    "source_sample_id": source_sample_id or sample_id,
                })
        if out:
            return out
    sample_id = job.get("sample_id", "")
    if not sample_id:
        return []
    return [{
        "sample_id": sample_id,
        "source_sample_id": job.get("source_sample_id", sample_id) or sample_id,
    }]


def _active_tertiary_jobs() -> list[dict]:
    active: list[dict] = []
    for job in list_jobs(limit=1000):
        job_id = job.get("job_id", "")
        if job.get("state") in ("done", "failed", "cancelled"):
            continue
        if not (job.get("running") or job.get("state") in ("queued", "running")):
            continue
        if job_id and not is_running(job_id) and job.get("state") != "queued":
            continue
        active.append(job)
    return active


def cleanup_nf_work() -> dict:
    """Skip active lineages, adopted work and published output references."""
    busy = set()
    for job in _active_tertiary_jobs():
        if job_host.foreign(job):
            continue                    # another host's work root, not this one
        mode = job.get('pipeline_type') or job.get('mode')
        busy.update({'dragen', 'nckuh'} if mode not in {'dragen', 'nckuh', 'inhouse'}
                    else {'nckuh' if mode == 'inhouse' else mode})
    handles = []
    try:
        # Also honor the pre-upgrade cache locks. Old workers do not yet hold
        # lifetime leases; process inspection fails closed for manual/orphan runs.
        for scope in ('dragen', 'nckuh'):
            for path in (nextflow_cache_lock_path(scope),
                         TERTIARY_JOBS_DIR / '.nextflow_locks' / f'{scope}.lock'):
                try:
                    handles.append(nextflow_work.open_lock(path, blocking=False))
                except BlockingIOError:
                    busy.add(scope)
        return nextflow_work.cleanup(
            _nf_work_root(), tertiary=True, busy_scopes=busy,
            output_roots=(PIPELINE_OUT_ROOT, LEGACY_PIPELINE_OUT_ROOT),
            preserve_paths=(config.PRS_WORK_ROOT,))
    finally:
        for handle in handles:
            handle.close()


def _latest_job_for_sample(sample_id: str) -> dict | None:
    jobs = [
        j for j in list_jobs(limit=1000)
        if any(
            s["sample_id"] == sample_id or s["source_sample_id"] == sample_id
            for s in _job_samples(j)
        )
    ]
    return jobs[0] if jobs else None


def _downloadable_nextflow_log(job: dict) -> Path | None:
    """Resolve only this job's preserved, complete Nextflow log snapshot."""
    job_id = str(job.get("job_id") or "")
    if not job_id:
        return None
    snapshot = _nextflow_log_path(job_id)
    return snapshot if snapshot.is_file() else None


def _job_mtime(job: dict) -> float:
    for key in ("finished_at", "started_at", "created_at"):
        raw = job.get(key)
        if not raw:
            continue
        try:
            return datetime.fromisoformat(str(raw).replace("Z", "+00:00")).timestamp()
        except ValueError:
            continue
    return 0.0


def list_pipeline_outputs() -> list[dict]:
    """List pipeline sample directories plus NGS-UI jobs without output."""
    out: list[dict] = []
    latest_jobs: dict[str, dict] = {}
    jobs_by_source: dict[str, tuple[dict, str]] = {}
    for job in list_jobs(limit=1000):
        for sample in _job_samples(job):
            sample_id = sample["sample_id"]
            source_sample_id = sample["source_sample_id"]
            if sample_id and sample_id not in latest_jobs:
                latest_jobs[sample_id] = job
            if source_sample_id and source_sample_id not in jobs_by_source:
                jobs_by_source[source_sample_id] = (job, sample_id)

    sample_dirs: dict[str, tuple[Path, str]] = {}
    # New unified output wins; legacy Nextflow output stays visible until
    # every case has been migrated.
    for output_root in (PIPELINE_OUT_ROOT, LEGACY_PIPELINE_OUT_ROOT):
        if output_root.is_dir():
            for child in output_root.iterdir():
                if not child.is_dir() or child.name.startswith(("_", ".")):
                    continue
                try:
                    _validate_sample_id(child.name)
                except ValueError:
                    continue
                source_job_entry = jobs_by_source.get(child.name)
                ui_sample_id = source_job_entry[1] if source_job_entry else child.name
                sample_dirs.setdefault(ui_sample_id, (child, child.name))

    for sample_id in set(sample_dirs) | set(latest_jobs):
        sample_entry = sample_dirs.get(sample_id)
        child = sample_entry[0] if sample_entry else None
        pipeline_sample_id = sample_entry[1] if sample_entry else ""
        job = latest_jobs.get(sample_id)
        try:
            output_mtime = child.stat().st_mtime if child else 0.0
        except OSError:
            output_mtime = 0.0
        acmg_dir = child / "03_acmg" if child else None
        has_acmg = bool(
            acmg_dir and acmg_dir.is_dir()
            and any(acmg_dir.glob("*.snv_indel.acmg.tsv"))
        )
        job_id = (job or {}).get("job_id", "")
        job_sample = None
        if job:
            job_sample = next(
                (s for s in _job_samples(job) if s["sample_id"] == sample_id),
                None,
            )
        out.append({
            "sample_id":     sample_id,
            "source_sample_id": (job_sample or {}).get("source_sample_id", pipeline_sample_id),
            "pipeline_sample_id": pipeline_sample_id,
            "mtime":         max(output_mtime, _job_mtime(job or {})),
            "has_output":    child is not None,
            "has_acmg":      has_acmg,
            "job_id":        job_id,
            "job_state":     (job or {}).get("state", ""),
            "log_available": bool(job_id and _log_path(job_id).is_file()),
            "nextflow_log_available": bool(
                job and _downloadable_nextflow_log(job)
            ),
        })
    out.sort(key=lambda row: row["mtime"], reverse=True)
    return out


def get_pipeline_output_log(sample_id: str) -> dict:
    """Return the complete most recent NGS-UI job log for a sample."""
    _validate_sample_id(sample_id)
    job = _latest_job_for_sample(sample_id)
    if not job:
        sample_dir = sample_layout.pipeline_sample_dir(sample_id)
        if not sample_dir.is_dir():
            raise FileNotFoundError(f"pipeline output or job not found: {sample_id}")
        return {"sample_id": sample_id, "job_id": "", "log": ""}
    job_id = job.get("job_id", "")
    return {
        "sample_id": sample_id,
        "job_id": job_id,
        "job_state": job.get("state", ""),
        "log": read_log(job_id),
        "postprocessing_log_available": (_job_dir(job_id)/'postprocessing.log').is_file(),
    }


def get_pipeline_nextflow_log(sample_id: str) -> tuple[Path, str]:
    """Return the latest job's preserved Nextflow log and download name."""
    _validate_sample_id(sample_id)
    job = _latest_job_for_sample(sample_id)
    if not job:
        raise FileNotFoundError(f"tertiary job not found: {sample_id}")
    path = _downloadable_nextflow_log(job)
    if path is None:
        raise FileNotFoundError(
            "完整 Nextflow log 尚未保存；執行中的 job 請等 Nextflow "
            f"結束，改版前的舊 job 不提供 shared log fallback：{sample_id}"
        )
    job_id = str(job.get("job_id") or "")
    filename = (
        f"{sample_id}.{job_id}.nextflow.log"
        if job_id
        else f"{sample_id}.nextflow.log"
    )
    return path, filename


def delete_pipeline_output(sample_id: str) -> dict:
    _validate_sample_id(sample_id)
    from ..workers.dragen_run import _acquire_sample_locks, _release_sample_locks
    handles = _acquire_sample_locks([sample_id, sample_layout.source_sample_id(sample_id)])
    try:
        from . import pgx_reannotation
        if {sample_id, sample_layout.source_sample_id(sample_id)} & pgx_reannotation.active_ids():
            raise RuntimeError("此個案的 PGx 更新仍在執行中，請先恢復原結果")
        result = _delete_pipeline_output(sample_id)
    finally:
        _release_sample_locks(handles)
    try:
        from .acmg_engine import recurrence
        recurrence.update_locked([], remove=[sample_id])
    except Exception:  # noqa: BLE001 — the recurrence table is rebuilt by its CLI
        pass
    try:
        from . import cnv_recurrence
        cnv_recurrence.update_locked([], remove=[sample_id])
    except Exception:  # noqa: BLE001 — scripts/update_cnv_recurrence.py --all rebuilds it
        pass
    return result


@category_store.serialized
def _delete_pipeline_output(sample_id: str) -> dict:
    """Delete UI/pipeline output and all NGS-UI job logs unless one is active."""
    _validate_sample_id(sample_id)
    from . import hla
    from . import somatic
    from . import prs_jobs
    if sample_id in prs_jobs.active_ids():
        raise RuntimeError("此個案的 PRS 分析仍在執行中")
    if sample_id in somatic.active_ids():
        raise RuntimeError("此個案的 Somatic 分析仍在執行中")
    jobs = [
        j for j in list_jobs(limit=1000)
        if any(
            s["sample_id"] == sample_id or s["source_sample_id"] == sample_id
            for s in _job_samples(j)
        )
    ]
    primary_job = jobs[0] if jobs else None
    matched_sample = None
    if primary_job:
        matched_sample = next(
            (
                s for s in _job_samples(primary_job)
                if s["sample_id"] == sample_id or s["source_sample_id"] == sample_id
            ),
            None,
        )
    source_sample_id = (matched_sample or {}).get("source_sample_id") or sample_id
    ui_sample_id = (matched_sample or {}).get("sample_id") or sample_id
    if {ui_sample_id, source_sample_id} & prs_jobs.active_ids():
        raise RuntimeError("此個案的 PRS 分析仍在執行中")
    if {ui_sample_id, source_sample_id} & somatic.active_ids():
        raise RuntimeError("此個案的 Somatic 分析仍在執行中")
    if hla.is_active(ui_sample_id) or hla.is_active(source_sample_id):
        raise RuntimeError("此個案的 HLA 分析仍在執行中")
    pipeline_sample_id = source_sample_id
    # Resolve the state path before deleting the unified sample tree.  Once the
    # layout marker is gone, state_dir() can no longer identify 08_postprocessing.
    ui_state_dir = sample_layout.state_dir(ui_sample_id)
    sample_dirs: set[Path] = set()
    for root in (PIPELINE_OUT_ROOT, LEGACY_PIPELINE_OUT_ROOT):
        ui_pipeline = root / ui_sample_id
        source_pipeline = root / source_sample_id
        if (ui_pipeline / "03_acmg").is_dir():
            sample_dirs.add(ui_pipeline)
            pipeline_sample_id = ui_sample_id
        elif source_pipeline.is_dir():
            sample_dirs.add(source_pipeline)
        elif ui_pipeline.is_dir():
            sample_dirs.add(ui_pipeline)
    ui_dirs = {
        sample_layout.unified_sample_dir(ui_sample_id),
        sample_layout.legacy_ui_root() / ui_sample_id,
    }
    if not any(path.is_dir() for path in sample_dirs | ui_dirs) and not jobs:
        raise FileNotFoundError(f"pipeline output or job not found: {sample_id}")
    for job in jobs:
        job_id = job.get("job_id", "")
        if job.get("state") in ("queued", "running") and is_running(job_id):
            raise RuntimeError(f"pipeline output is still in use: {sample_id}")
    from . import prs_paths
    prs_workspace = prs_paths.workspace_for_deletion(ui_sample_id)
    hla.forget(ui_sample_id)
    deleted: list[str] = []
    if prs_workspace is not None:
        shutil.rmtree(prs_workspace)
        deleted.append(str(prs_workspace))
    for path in sorted(sample_dirs | ui_dirs, key=str):
        if path.is_dir():
            shutil.rmtree(path)
            deleted.append(str(path))
    for job in jobs:
        if (job.get("sample_count") or 1) > 1:
            remaining = [
                sample for sample in (job.get("samples") or [])
                if not (
                    sample.get("sample_id") == ui_sample_id
                    or sample.get("source_sample_id") == pipeline_sample_id
                )
            ]
            job_id = job.get("job_id", "")
            if remaining:
                job = dict(job)
                job["samples"] = remaining
                job["sample_ids"] = [s.get("sample_id", "") for s in remaining if s.get("sample_id")]
                job["source_sample_ids"] = [
                    s.get("source_sample_id", "") for s in remaining if s.get("source_sample_id")
                ]
                job["sample_count"] = len(remaining)
                job["sample_id"] = job["sample_ids"][0] if job["sample_ids"] else ""
                job["source_sample_id"] = (
                    job["source_sample_ids"][0] if job["source_sample_ids"] else job["sample_id"]
                )
                save_state(job_id, job)
                deleted.append(f"{_job_dir(job_id)}/state.json sample entry")
            else:
                job_dir = _job_dir(job_id)
                if job_dir.is_dir():
                    shutil.rmtree(job_dir)
                    deleted.append(str(job_dir))
            continue
        job_dir = _job_dir(job.get("job_id", ""))
        if job_dir.is_dir():
            shutil.rmtree(job_dir)
            deleted.append(str(job_dir))
    for job in somatic.jobs(ui_sample_id):
        path = somatic.job_dir(job["run_id"])
        if path.is_dir():
            shutil.rmtree(path)
            deleted.append(str(path))
    for job in prs_jobs.jobs(ui_sample_id):
        path = prs_jobs.job_dir(job["job_id"])
        if path.is_dir():
            shutil.rmtree(path)
            deleted.append(str(path))
    from . import sample_loader
    sample_loader.invalidate_sample_cache(ui_state_dir)
    sample_loader.remove_case_table_row(ui_sample_id)
    from . import unregistered_samples
    unregistered_samples.refresh_samples([ui_sample_id, pipeline_sample_id])
    return {"sample_id": ui_sample_id, "source_sample_id": pipeline_sample_id, "deleted": deleted}


# ── Job spawn ──────────────────────────────────────────────────────

def start_job(
    vcf_path: str,
    sample_id: str,
    *,
    source_sample_id: str = "",
    mode: str = "dragen",
    seq_type: str = "",
    with_research_only: bool = False,
    with_pgx: bool = True,
    with_prs: bool = False,
    mito_vcf: str = "",
    samples: list[dict] | None = None,
    requested_by: str = "",
) -> str:
    """Spawn a detached worker that runs the chosen pipeline chain.

    mode = "dragen" → DRAGEN germline; v3.1 sample sheet uses
                       {input_dir}/vcf.gz/{source_sample_id}.hard-filtered.vcf.gz.
    mode = "inhouse" → NCKUH ensemble output; v3.x sample sheet uses
                       {input_dir}/04_snv_indel/{source_sample_id}.ensemble.fixed.vcf.gz.
                       seq_type should be WES or WGS. CNV/SV AnnotSV
                       output always comes from the pipeline. mito_vcf is
                       retained in job metadata only; v3.2 pipeline output
                       04_mito/{sample}.mito.tsv is copied back to the UI.

    Returns the job_id. The worker writes state.json + log.txt under
    TERTIARY_JOBS_DIR/<job_id>/; the route polls.
    """
    batch_samples: list[dict] = []
    if samples is not None:
        if not samples:
            raise ValueError("samples must not be empty")
        for item in samples:
            if not isinstance(item, dict):
                raise ValueError("each sample must be an object")
            sample_mode = (item.get("mode") or mode or "dragen").strip()
            if sample_mode not in ("dragen", "inhouse"):
                raise ValueError(f"unknown mode: {sample_mode}")
            sample_vcf = Path((item.get("vcf_path") or "").strip())
            if not sample_vcf.is_file():
                raise FileNotFoundError(f"VCF not found: {sample_vcf}")
            sample_id_i = (item.get("sample_id") or "").strip()
            if not sample_id_i:
                raise ValueError("sample_id required")
            sample_id_i = _default_ui_sample_id(sample_id_i, sample_mode)
            _validate_sample_id(sample_id_i)
            source_id_i = (item.get("source_sample_id") or "").strip() or infer_source_sample_id(sample_vcf, sample_mode)
            _validate_sample_id(source_id_i)
            default_seq = "WGS" if sample_mode == "dragen" else _infer_seq_type_from_size(sample_vcf.stat().st_size)
            batch_samples.append({
                "mode": sample_mode,
                "vcf_path": str(sample_vcf),
                "sample_id": sample_id_i,
                "source_sample_id": source_id_i,
                "seq_type": _normalize_seq_type(item.get("seq_type"), default=default_seq),
                "mito_vcf": (item.get("mito_vcf") or "").strip(),
            })
        modes = {s["mode"] for s in batch_samples}
        if len(modes) != 1:
            raise ValueError("samples in one job must all use the same mode")
        mode = batch_samples[0]["mode"]
        vcf = Path(batch_samples[0]["vcf_path"])
        sample_id = batch_samples[0]["sample_id"]
        source_sample_id = batch_samples[0]["source_sample_id"]
    else:
        if mode not in ("dragen", "inhouse"):
            raise ValueError(f"unknown mode: {mode}")
        vcf = Path(vcf_path)
        if not vcf.is_file():
            raise FileNotFoundError(f"VCF not found: {vcf_path}")
        if not sample_id:
            raise ValueError("sample_id required")
        sample_id = _default_ui_sample_id(sample_id, mode)
        _validate_sample_id(sample_id)
        source_sample_id = source_sample_id or infer_source_sample_id(vcf, mode)
        _validate_sample_id(source_sample_id)
        default_seq = "WGS" if mode == "dragen" else _infer_seq_type_from_size(vcf.stat().st_size)
        batch_samples = [{
            "mode": mode,
            "vcf_path": str(vcf),
            "sample_id": sample_id,
            "source_sample_id": source_sample_id,
            "seq_type": _normalize_seq_type(seq_type, default=default_seq),
            "mito_vcf": mito_vcf,
        }]

    sample_ids = [s["sample_id"] for s in batch_samples]
    source_sample_ids = [s["source_sample_id"] for s in batch_samples]
    if len(set(sample_ids)) != len(sample_ids):
        raise ValueError("duplicate UI sample_id in tertiary batch")
    if len(set(source_sample_ids)) != len(source_sample_ids):
        raise ValueError("duplicate source_sample_id in tertiary batch")
    requested_ids = set(sample_ids) | set(source_sample_ids)
    conflicts = sorted(requested_ids & active_sample_ids())
    if conflicts:
        raise RuntimeError(
            "tertiary analysis is already running for: " + ", ".join(conflicts)
        )

    if with_prs:
        from . import prs_jobs
        prs_jobs.settings()  # Fail early on missing resources, before a long tertiary run.

    scope = "dragen" if mode == "dragen" else "nckuh"
    # Locations in force now (settings page); the whole job uses this set.
    job_env = default_paths.job_env()
    work_root = _nf_work_root()
    job_env["NGS_UI_TERTIARY_NF_WORK_ROOT"] = str(work_root)
    with nextflow_work.acquire_lease(work_root, scope) as work_lease:
        job_id = f"{int(time.time())}-{uuid.uuid4().hex[:8]}"
        jdir = _job_dir(job_id)
        jdir.mkdir(parents=True, exist_ok=True)

        created_at = _now()
        save_state(job_id, {
            "job_id":         job_id,
            "mode":           mode,
            "vcf_path":       str(vcf),
            "sample_id":      sample_id,
            "source_sample_id": source_sample_id,
            "sample_ids":     sample_ids,
            "source_sample_ids": source_sample_ids,
            "sample_count":   len(batch_samples),
            "samples":        batch_samples,
            "pipeline_type":  "dragen" if mode == "dragen" else "nckuh",
            "with_research_only": with_research_only,
            # Compatibility for older job-list frontends/state readers.
            "with_extra_vep": with_research_only,
            "with_pgx":       with_pgx,
            "with_prs":       with_prs,
            "mito_vcf":       mito_vcf,
            "state":          "queued",
            "step":           "queued",
            "created_at":     created_at,
            "started_at":     None,
            "finished_at":    None,
            "error":          None,
            "step_started_at": created_at,
            "step_history":   [{"step": "queued", "started_at": created_at}],
            "nextflow_step_history": [],
            "paths":          default_paths.snapshot_of(job_env),
            "host":           job_host.current(),
            "requested_by":   requested_by,
        })

        log_fh = _log_path(job_id).open("w", buffering=1)
        batch_path = _job_dir(job_id) / "batch.json"
        batch_path.write_text(
            json.dumps({"samples": batch_samples}, ensure_ascii=False, indent=2),
            encoding="utf-8",
        )
        cmd = [
            sys.executable, "-m", "app.workers.dragen_run",
            "--job-id",  job_id,
            "--batch-json", str(batch_path),
            "--mode",    mode,
        ]
        if with_research_only:
            cmd.append("--research-only")
        if with_prs:
            cmd.append("--with-prs")
        if not with_pgx:
            cmd.append("--without-pgx")
        if mito_vcf: cmd += ["--mito-vcf", mito_vcf]

        env = dict(job_env)
        env.setdefault("PYTHONPATH", str(REPO_ROOT / "backend"))

        env.update(nextflow_work.lease_env(work_root, scope, work_lease))
        proc = subprocess.Popen(
            cmd,
            stdout=log_fh, stderr=subprocess.STDOUT,
            cwd=str(REPO_ROOT),
            env=env,
            start_new_session=True,
            pass_fds=(work_lease.fileno(),),
        )
        _pid_path(job_id).write_text(str(proc.pid))
        return job_id


def nextflow_cache_lock_path(scope: str) -> Path:
    """Per-host lock of one mode's shared Nextflow session cache.

    Each host has its own Nextflow work root and cache, so hosts must not
    wait on each other: ``{host}-{dragen,nckuh}.lock``.
    """
    return TERTIARY_JOBS_DIR / ".nextflow_locks" / f"{config.HOST_ROLE}-{scope}.lock"


CANCEL_REQUEST = "cancel.request"


def cancel_request_path(job_id: str) -> Path:
    return _job_dir(job_id) / CANCEL_REQUEST


def cancel_requested(job_id: str) -> bool:
    try:
        return cancel_request_path(job_id).is_file()
    except (OSError, ValueError):
        return False


def cancel_job(job_id: str, *, user: str = "") -> bool:
    """Best-effort: SIGTERM the worker process group.

    A job running on another host cannot be signalled from here; write
    ``cancel.request`` instead, which that worker polls (``dragen_run``) and
    then terminates itself the same way.
    """
    state = load_state(job_id)
    if job_host.foreign(state):
        if (state or {}).get("state") not in {"queued", "running"}:
            return False
        request = {"requested_at": _now(), "requested_on": job_host.current(), "user": user}
        # Only the worker writes the state: an update here could overwrite its
        # final state.  Readers see the request file (cancel_requested()).
        cancel_request_path(job_id).write_text(json.dumps(request, ensure_ascii=False), encoding="utf-8")
        return True
    pid_file = _pid_path(job_id)
    if not pid_file.is_file():
        return False
    try:
        pid = int(pid_file.read_text().strip())
    except (ValueError, OSError):
        return False
    try:
        os.killpg(os.getpgid(pid), signal.SIGTERM)
    except (ProcessLookupError, PermissionError, OSError):
        return False
    st = load_state(job_id) or {}
    st.update({"state": "cancelled", "finished_at": _now()})
    save_state(job_id, st)
    return True
