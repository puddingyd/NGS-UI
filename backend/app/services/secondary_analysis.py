"""Secondary-analysis FASTQ indexing and DGX-2 samplesheet helpers."""
from __future__ import annotations

import csv
import json
import os
import re
import shlex
import shutil
import subprocess
from datetime import datetime, timedelta, timezone
from pathlib import Path

from . import host_paths, nextflow_work, secondary_progress

from ..config import (
    SECONDARY_DGX_ENV_SCRIPT,
    SECONDARY_DGX_LAUNCH_ROOT,
    SECONDARY_DGX_OUTPUT_ROOT,
    SECONDARY_DGX_RAW_ROOT,
    SECONDARY_DGX_SAMPLESHEET_STAGING_ROOT,
    SECONDARY_DGX_WORK_ROOT,
    SECONDARY_FASTQ_INDEX_PATH,
    SECONDARY_FASTQ_INDEX_TTL_HOURS,
    SECONDARY_JOBS_DIR,
    SECONDARY_LAUNCH,
    SECONDARY_OUTPUT_ROOT,
    SECONDARY_SAMPLESHEET_STAGING_ROOT,
    SECONDARY_SSH,
    SECONDARY_SSH_ENV_FILE,
    SECONDARY_SSH_HOST,
    SECONDARY_SSH_KEY,
    SECONDARY_WES_FASTQ_ROOTS,
    SECONDARY_WGS_FASTQ_ROOTS,
)

TAIPEI_TZ = timezone(timedelta(hours=8))
_SAMPLE_ID_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]{0,127}$")
_NEXTSEQ_RE = re.compile(r"^(.+)_S\d+_R([12])_001\.fastq\.gz$", re.I)
_WGS_LANE_RE = re.compile(r"^(.+)_S\d+_L(\d{3})_R([12])_001\.fastq\.gz$", re.I)
_REANALYSIS_RE = re.compile(r"^(.+)\.R([12])\.clean\.fastq\.gz$", re.I)
_FASTQ_INDEX_SCHEMA_VERSION = 2


def _now() -> str:
    return datetime.now(TAIPEI_TZ).strftime("%Y-%m-%d %H:%M:%S")


def _validate_sample_id(sample_id: str) -> str:
    sid = (sample_id or "").strip()
    if not _SAMPLE_ID_RE.match(sid):
        raise ValueError("sample_id must match [A-Za-z0-9][A-Za-z0-9._-]{0,127}")
    return sid


def _find_fastqs(root: Path) -> list[Path]:
    if not root.is_dir():
        return []
    try:
        proc = subprocess.run(
            ["find", str(root), "-type", "f", "-name", "*.fastq.gz"],
            check=False,
            capture_output=True,
            text=True,
        )
        if proc.returncode == 0:
            return [Path(line) for line in proc.stdout.splitlines() if line]
    except OSError:
        pass
    return list(root.glob("**/*.fastq.gz"))


def _first_existing_parent(path: Path, roots: list[Path]) -> Path | None:
    try:
        rp = path.resolve()
    except OSError:
        return None
    for root in roots:
        if not root.exists():
            continue
        try:
            rr = root.resolve()
        except OSError:
            continue
        try:
            rp.relative_to(rr)
            return root
        except ValueError:
            continue
    return None


def _run_name_for_nextseq(path: Path) -> str:
    parts = path.parts
    if "Analysis" in parts:
        idx = parts.index("Analysis")
        if idx > 0:
            return parts[idx - 1]
    return path.parent.name


def _batch_date_from_run(run: str) -> str:
    m8 = re.search(r"(?<!\d)(20\d{6})(?!\d)", run or "")
    if m8:
        return m8.group(1)[2:]
    m6 = re.search(r"(?<!\d)(\d{6})(?!\d)", run or "")
    if m6:
        return m6.group(1)
    return datetime.now(TAIPEI_TZ).strftime("%y%m%d")


def _run_sort_date(run: str) -> int:
    try:
        return int(_batch_date_from_run(run))
    except ValueError:
        return 0


def _entry(
    *,
    seq_type: str,
    sample_id: str,
    fastq_1: Path,
    fastq_2: Path,
    run: str,
    input_dir: Path,
    lane: str = "",
    reanalysis: bool = False,
    source_sample_id: str = "",
) -> dict:
    try:
        st = fastq_1.stat()
    except OSError:
        st = None
    return {
        "seq_type": seq_type,
        "sample_id": sample_id,
        "source_sample_id": source_sample_id or sample_id,
        "fastq_1": str(fastq_1),
        "fastq_2": str(fastq_2),
        "run": run,
        "input_dir": str(input_dir),
        "lane": lane,
        "reanalysis": reanalysis,
        "size": (st.st_size if st else 0),
        "mtime": (st.st_mtime if st else 0),
    }


def _paths_under(root: Path, paths: list[Path]) -> list[Path]:
    resolved = root.resolve()
    return [p for p in paths if p.is_relative_to(resolved)]


def list_wes_fastqs(*, strict_prefixes: tuple[str, ...] = (), paths=None) -> list[dict]:
    grouped: dict[tuple[str, str, str], dict[str, Path]] = {}
    reanalysis_grouped: dict[Path, dict[str, Path]] = {}
    for root in SECONDARY_WES_FASTQ_ROOTS:
        for p in (_find_fastqs(root) if paths is None else _paths_under(root, paths)):
            name = p.name
            m_re = _REANALYSIS_RE.match(name)
            if "Reanalysis" in str(root) or m_re:
                if m_re:
                    reanalysis_grouped.setdefault(p.parent, {})[m_re.group(2)] = p
                continue
            m = _NEXTSEQ_RE.match(name)
            if not m:
                continue
            sample, read = m.group(1), m.group(2)
            run = _run_name_for_nextseq(p)
            key = (sample, run, str(p.parent))
            grouped.setdefault(key, {})[read] = p

    out: list[dict] = []
    incomplete: list[str] = []
    for (sample, run, input_dir), reads in grouped.items():
        if "1" in reads and "2" in reads:
            out.append(_entry(
                seq_type="WES",
                sample_id=sample,
                fastq_1=reads["1"],
                fastq_2=reads["2"],
                run=run,
                input_dir=Path(input_dir),
            ))
        elif strict_prefixes and sample.startswith(strict_prefixes):
            incomplete.append(f"{sample} ({input_dir})")
    for folder, reads in reanalysis_grouped.items():
        if "1" not in reads or "2" not in reads:
            if strict_prefixes and folder.name.startswith(strict_prefixes):
                incomplete.append(f"{folder.name} ({folder})")
            continue
        sample = folder.name
        source = _REANALYSIS_RE.match(reads["1"].name).group(1)
        out.append(_entry(
            seq_type="WES",
            sample_id=sample,
            source_sample_id=source,
            fastq_1=reads["1"],
            fastq_2=reads["2"],
            run=folder.parent.name,
            input_dir=folder,
            reanalysis=True,
        ))
    if incomplete:
        raise ValueError("WES FASTQ 缺少 R1/R2 配對：" + ", ".join(sorted(incomplete)))
    out.sort(key=lambda r: (-_run_sort_date(r.get("run", "")), r["sample_id"]))
    return out


def list_wgs_fastqs(*, paths=None) -> list[dict]:
    lanes: dict[tuple[str, str, str, str], dict[str, Path]] = {}
    for root in SECONDARY_WGS_FASTQ_ROOTS:
        for p in (_find_fastqs(root) if paths is None else _paths_under(root, paths)):
            if p.name.endswith(".md5"):
                continue
            run = p.parent.parent.name if p.parent.name == "fastq.gz" else p.parent.name
            m = _WGS_LANE_RE.match(p.name)
            if m:
                sample, lane, read = m.group(1), f"L{m.group(2)}", m.group(3)
                lanes.setdefault((sample, run, str(p.parent), lane), {})[read] = p

    grouped_samples: dict[tuple[str, str, str], list[dict]] = {}
    for (sample, run, input_dir, lane), reads in lanes.items():
        if "1" in reads and "2" in reads:
            grouped_samples.setdefault((sample, run, input_dir), []).append({
                "lane": lane,
                "fastq_1": str(reads["1"]),
                "fastq_2": str(reads["2"]),
            })

    out: list[dict] = []
    for (sample, run, input_dir), sample_lanes in grouped_samples.items():
        sample_lanes.sort(key=lambda item: item["lane"])
        first = sample_lanes[0]
        total_size = 0
        latest_mtime = 0.0
        for lane_payload in sample_lanes:
            for path_key in ("fastq_1", "fastq_2"):
                try:
                    stat = Path(lane_payload[path_key]).stat()
                except OSError:
                    continue
                total_size += stat.st_size
                latest_mtime = max(latest_mtime, stat.st_mtime)
        row = _entry(
            seq_type="WGS",
            sample_id=sample,
            fastq_1=Path(first["fastq_1"]),
            fastq_2=Path(first["fastq_2"]),
            run=run,
            input_dir=Path(input_dir),
        )
        row.update({
            "lanes": sample_lanes,
            "lane_count": len(sample_lanes),
            "fastq_file_count": len(sample_lanes) * 2,
            "size": total_size,
            "mtime": latest_mtime,
        })
        out.append(row)
    out.sort(key=lambda r: (-_run_sort_date(r.get("run", "")), r["sample_id"]))
    return out


def load_index() -> dict | None:
    from . import file_index
    shared = file_index.load_view("secondary")
    if shared is not None:
        return shared
    p = SECONDARY_FASTQ_INDEX_PATH
    if not p.is_file():
        return None
    try:
        idx = json.loads(p.read_text(encoding="utf-8"))
    except (json.JSONDecodeError, OSError):
        return None
    if idx.get("schema_version") != _FASTQ_INDEX_SCHEMA_VERSION:
        return None
    return idx


def save_index(idx: dict) -> None:
    p = SECONDARY_FASTQ_INDEX_PATH
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(idx, ensure_ascii=False, indent=2), encoding="utf-8")
    tmp.replace(p)


def refresh_index() -> dict:
    """Compatibility entry point; all discovery now shares one generation."""
    from . import file_index
    return file_index.refresh()["secondary"]


def index_is_stale(idx: dict | None) -> bool:
    # Legacy JSON is displayable while the first shared generation is built.
    if not idx or "generation" not in idx:
        return True
    from . import file_index
    return file_index.stale(idx)


def _server_path_to_dgx(path: str) -> str:
    raw = str(path)
    replacements = [
        (str(SECONDARY_SAMPLESHEET_STAGING_ROOT), str(SECONDARY_DGX_SAMPLESHEET_STAGING_ROOT)),
        (str(SECONDARY_OUTPUT_ROOT), str(SECONDARY_DGX_OUTPUT_ROOT)),
        ("/home/datalake_Raw", str(SECONDARY_DGX_RAW_ROOT)),
        ("/home/datalake_Intermediate", "/datalake_Intermediate"),
    ]
    for src, dst in replacements:
        if raw == src or raw.startswith(src + "/"):
            return dst + raw[len(src):]
    if raw == "/home" or raw.startswith("/home/"):
        return raw[5:] or "/"
    return raw


def _unique_batch_name(base: str) -> str:
    name = base
    i = 2
    while (
        (SECONDARY_OUTPUT_ROOT / name).exists()
        or (SECONDARY_SAMPLESHEET_STAGING_ROOT / name).exists()
    ):
        name = f"{base}_{i}"
        i += 1
    return name


def suggest_batch_name(seq_type: str, samples: list[dict]) -> str:
    seq = (seq_type or samples[0].get("seq_type") or "WES").upper()
    runs = [str(s.get("run") or "") for s in samples if s.get("run")]
    date = _batch_date_from_run(runs[0] if runs else "")
    return _unique_batch_name(f"{date}_{seq}")


def _validate_fastq_pair(f1: Path, f2: Path) -> None:
    roots = SECONDARY_WES_FASTQ_ROOTS + SECONDARY_WGS_FASTQ_ROOTS
    for p in (f1, f2):
        if not p.is_file():
            raise FileNotFoundError(f"FASTQ not found: {p}")
        if _first_existing_parent(p, roots) is None:
            raise ValueError(f"FASTQ is outside configured roots: {p}")


def _normalize_wgs_lanes(payload: dict) -> list[dict]:
    raw_lanes = payload.get("lanes")
    if not isinstance(raw_lanes, list) or not raw_lanes:
        raw_lanes = [payload]
    normalized: list[dict] = []
    seen: set[str] = set()
    source_sample_id = ""
    for raw in raw_lanes:
        lane = str(raw.get("lane") or "").strip().upper()
        f1 = Path(str(raw.get("fastq_1") or ""))
        f2 = Path(str(raw.get("fastq_2") or ""))
        m1 = _WGS_LANE_RE.match(f1.name)
        m2 = _WGS_LANE_RE.match(f2.name)
        if (
            not re.fullmatch(r"L\d{3}", lane)
            or not m1
            or not m2
            or m1.group(1) != m2.group(1)
            or m1.group(2) != m2.group(2)
            or m1.group(3) != "1"
            or m2.group(3) != "2"
            or lane != f"L{m1.group(2)}"
        ):
            raise ValueError("WGS samplesheet must use matching L00x R1/R2 lane FASTQs, not merged FASTQs")
        if lane in seen:
            raise ValueError(f"duplicate WGS lane: {lane}")
        if source_sample_id and m1.group(1) != source_sample_id:
            raise ValueError("all WGS lanes in one selection must belong to the same source sample")
        _validate_fastq_pair(f1, f2)
        source_sample_id = m1.group(1)
        seen.add(lane)
        normalized.append({"lane": lane, "fastq_1": str(f1), "fastq_2": str(f2)})
    normalized.sort(key=lambda item: item["lane"])
    return normalized


def _normalize_sample(payload: dict, seq_type: str) -> dict:
    sample_id = _validate_sample_id(payload.get("sample_id") or "")
    if seq_type == "WGS":
        wgs_lanes = _normalize_wgs_lanes(payload)
        f1 = Path(wgs_lanes[0]["fastq_1"])
        f2 = Path(wgs_lanes[0]["fastq_2"])
        lane = ""
    else:
        f1 = Path(str(payload.get("fastq_1") or ""))
        f2 = Path(str(payload.get("fastq_2") or ""))
        _validate_fastq_pair(f1, f2)
        lane = (payload.get("lane") or "").strip()
        wgs_lanes = []
    return {
        "sample_id": sample_id,
        "source_sample_id": payload.get("source_sample_id") or sample_id,
        "fastq_1": str(f1),
        "fastq_2": str(f2),
        "sex": (payload.get("sex") or "unknown").strip().lower() or "unknown",
        "lane": lane,
        "seq_type": seq_type,
        "run": payload.get("run") or "",
        "input_dir": payload.get("input_dir") or str(f1.parent),
        "reanalysis": bool(payload.get("reanalysis")),
        "lanes": wgs_lanes,
    }


def _runner_script(batch_name: str, seq_type: str) -> str:
    """The Bash runner for one batch (Nextflow, then WES QC); no tmux."""
    seq = (seq_type or "").strip().upper()
    profile = "dgx" if seq == "WES" else "dgx_single"
    run_gcnv = " \\\n    --run_gcnv true" if seq == "WES" else ""
    extended_analysis = (
        " \\\n    --run_manta"
        " \\\n    --run_expansionhunter"
        " \\\n    --run_automap"
    )
    staged_sheet = SECONDARY_DGX_SAMPLESHEET_STAGING_ROOT / batch_name / "samplesheet.csv"
    qc_preflight = ""
    qc_run = ""
    completion = "Nextflow finished successfully."
    if seq == "WES":
        qc_preflight = '''NGS2_STAGE="QC preflight"
QC_SCRIPT="${PIPELINE_CODE}/scripts/secondary_qc_report.py"
QC_CONFIG="${LAUNCH_DIR}/secondary_qc.config.flat"
if [ ! -r "${QC_SCRIPT}" ]; then
    echo "[NGS2] Missing QC script: ${QC_SCRIPT}. Upload scripts/secondary_qc_report.py before running WES." >&2
    exit 2
fi
mkdir -p "${OUT_DIR}/pipeline_info"
nextflow -log "${LAUNCH_DIR}/secondary_qc.config.log" -c "${PIPELINE_CONFIG}" config "${PIPELINE_CODE}" -profile dgx -flat > "${QC_CONFIG}.tmp"
mv -f "${QC_CONFIG}.tmp" "${QC_CONFIG}"
python3 "${QC_SCRIPT}" --out-dir "${OUT_DIR}" --samplesheet "${OUT_DIR}/samplesheet.csv" --nextflow-config "${QC_CONFIG}" --check-only

'''
        qc_run = '''
NGS2_STAGE="QC report"
python3 "${QC_SCRIPT}" --out-dir "${OUT_DIR}" --samplesheet "${OUT_DIR}/samplesheet.csv" --nextflow-config "${QC_CONFIG}" 2>&1 | tee "${OUT_DIR}/pipeline_info/report_summary.log"
echo "[NGS2] QC report: ${OUT_DIR}/pipeline_info/report_summary.csv (review each sample's PASS/FAIL)"
'''
        completion = "Nextflow and QC report completed. Check the CSV for sample QC results."
    return f"""set -euo pipefail
BATCH_NAME="{batch_name}"
OUT_DIR="{SECONDARY_DGX_OUTPUT_ROOT}/${{BATCH_NAME}}"
LAUNCH_DIR="{SECONDARY_DGX_LAUNCH_ROOT}/${{BATCH_NAME}}"
WORK_DIR="{SECONDARY_DGX_WORK_ROOT}/${{BATCH_NAME}}"
STAGED_SAMPLESHEET="{staged_sheet}"
NEXTFLOW_LOG="${{OUT_DIR}}/nextflow.log"
ORIGINAL_UMASK="$(umask)"
NGS2_STAGE="setup"
NEXTFLOW_STARTED=0

finish() {{
    status=$?
    set +e
    trap - EXIT
    if [ "${{NEXTFLOW_STARTED}}" -eq 1 ] && [ -f "${{LAUNCH_DIR}}/.nextflow.log" ]; then
        cp -f "${{LAUNCH_DIR}}/.nextflow.log" "${{NEXTFLOW_LOG}}"
        echo
        echo "[NGS2] Nextflow log copied to: ${{NEXTFLOW_LOG}}"
    else
        echo
        echo "[NGS2] No Nextflow run log to copy for this launch."
    fi
    if [ "${{status}}" -eq 0 ]; then
        echo "[NGS2] DONE: {completion}"
    else
        echo "[NGS2] FAILED: ${{NGS2_STAGE}}; exit status ${{status}}"
    fi
    echo "[NGS2] tmux pane kept open. Type 'exit' to close this shell."
    umask "${{ORIGINAL_UMASK}}"
    exit "${{status}}"
}}
trap finish EXIT

source "{SECONDARY_DGX_ENV_SCRIPT}"
umask 0002
mkdir -p "${{OUT_DIR}}" "${{LAUNCH_DIR}}" "${{WORK_DIR}}"
cp "${{STAGED_SAMPLESHEET}}" "${{OUT_DIR}}/samplesheet.csv"
cd "${{LAUNCH_DIR}}"

{qc_preflight}NGS2_STAGE="Nextflow"
NEXTFLOW_STARTED=1
nextflow -c "${{PIPELINE_CONFIG}}" run "${{PIPELINE_CODE}}/main.nf" \\
    -profile {profile} \\
    --input_csv "${{OUT_DIR}}/samplesheet.csv" \\
    --seq_type {seq_type}{run_gcnv} \\
    --out_dir "${{OUT_DIR}}"{extended_analysis} \\
    -w "${{WORK_DIR}}" \\
    -resume{qc_run}
"""


def _launch_command(batch_name: str, seq_type: str) -> str:
    session = f"ngs2_{batch_name}"
    script_path = f"/tmp/{session}.sh"
    guard_path = f"/tmp/{session}.guard.py"
    guard_source = Path(nextflow_work.__file__).read_text(encoding="utf-8")
    guarded_run = shlex.join([
        'python3', guard_path, 'run-one', str(SECONDARY_DGX_WORK_ROOT),
        batch_name, 'bash', script_path,
    ])
    # The interactive pane is outside the lease: finishing the pipeline/QC
    # releases protection even when the operator leaves tmux open.
    pane_command = guarded_run + '; exec bash -i'
    return f"""cat > "{guard_path}" <<'NGS2_GUARD_EOF'
{guard_source}
NGS2_GUARD_EOF
cat > "{script_path}" <<'NGS2_EOF'
{_runner_script(batch_name, seq_type)}NGS2_EOF
tmux new-session -d -s "{session}" {shlex.quote(pane_command)}
tmux attach -t "{session}"
"""


_ANSI_RE = re.compile(r"\x1b\[[0-9;?]*[ -/]*[@-~]")
_LOG_TAIL_BYTES = 64 * 1024
# A detached tmux session is 80x24 by default: Nextflow then shortens the
# process names ("CAL…") and lists only ~20 processes ("Plus 21 more").
# 130 columns fit the 920px secondary modal at the screen's 10.5px font.
PANE_WIDTH = 130
PANE_HEIGHT = 100
SCREEN_FILE = "screen.txt"
HISTORY_LINES = 5000
END_MARKER = "[NGS2] 結束"
_SGR_KEEP_RE = re.compile(r"\x1b\[[0-9;?]*[ -/]*[@-~]")


def _session(batch_name: str) -> str:
    return f"ngs2_{batch_name}"


def _local_launch_status() -> dict:
    """Whether the batch can run in tmux on this host (DGX)."""
    if not shutil.which("tmux"):
        return {"can_launch": False, "reason": "這台沒有 tmux。"}
    if SECONDARY_LAUNCH not in {"1", "true", "yes", "on"}:
        if not SECONDARY_DGX_WORK_ROOT.is_dir():
            return {"can_launch": False,
                    "reason": f"這台看不到二級工作目錄 {SECONDARY_DGX_WORK_ROOT}，請複製指令到 DGX 執行。"}
        if not Path(SECONDARY_DGX_ENV_SCRIPT).is_file():
            return {"can_launch": False, "reason": f"這台沒有二級環境檔 {SECONDARY_DGX_ENV_SCRIPT}。"}
    return {"can_launch": True, "reason": ""}


def _ssh_launch_status() -> dict | None:
    """Start on DGX over SSH (DGM); None when NGS_UI_SECONDARY_SSH is unset."""
    if not SECONDARY_SSH:
        return None
    if not shutil.which("ssh"):
        return {"can_launch": False, "reason": "這台沒有 ssh 指令。"}
    if not SECONDARY_SSH_KEY.is_file():
        return {"can_launch": False, "reason": f"找不到 SSH 金鑰 {SECONDARY_SSH_KEY}。"}
    return {"can_launch": True, "reason": "", "via": "ssh", "target": SECONDARY_SSH_HOST}


def launch_status() -> dict:
    """Whether this host's web page can start a batch.

    Here (tmux on this host): auto only where the DGX work root, its
    environment script and tmux all exist, i.e. on DGX.  Otherwise, when
    NGS_UI_SECONDARY_SSH is set (DGM), on DGX over SSH.  Else the page keeps
    the copy-and-paste command.
    """
    if SECONDARY_LAUNCH in {"0", "false", "no", "off"}:
        return {"can_launch": False, "reason": "這台設定為不從網頁啟動二級（NGS_UI_SECONDARY_LAUNCH=0）。"}
    local = _local_launch_status()
    if local["can_launch"]:
        return {**local, "via": "local", "target": _host()}
    return _ssh_launch_status() or local


def _tmux_alive(session: str) -> bool:
    try:
        return subprocess.run(["tmux", "has-session", "-t", f"={session}"],
                              stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                              timeout=10).returncode == 0
    except (OSError, subprocess.SubprocessError):
        return False


class LaunchConflict(RuntimeError):
    """Another batch is running, or this batch's tmux session exists."""


# Only these keys of the remote host's env file reach the batch: the file
# also holds secrets.
_SSH_ENV_KEYS = ("PATH", "LANG", "JAVA_BIN")
_SSH_CONFLICT = 9          # remote: the tmux session exists
_RUNNING_CONFLICT = 4      # remote guard running-owner: another batch runs


def _remote_env() -> dict[str, str]:
    """PATH, LANG and JAVA_BIN from the remote host's systemd env file."""
    values: dict[str, str] = {}
    try:
        lines = SECONDARY_SSH_ENV_FILE.read_text(encoding="utf-8").splitlines()
    except OSError:
        return values
    for line in lines:
        line = line.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        key, _, value = line.partition("=")
        key = key.strip()
        if key.startswith("export "):
            key = key[len("export "):].strip()
        value = value.strip()
        if len(value) >= 2 and value[0] == value[-1] and value[0] in "\"'":
            value = value[1:-1]
        if key in _SSH_ENV_KEYS and value:
            values[key] = value
    return values


def _ssh(command: str, *, stdin: str = "", timeout: int = 60) -> subprocess.CompletedProcess:
    return subprocess.run(
        ["ssh", "-i", str(SECONDARY_SSH_KEY), "-o", "BatchMode=yes", "-o", "IdentitiesOnly=yes",
         "-o", "ConnectTimeout=10", SECONDARY_SSH, command],
        input=stdin, capture_output=True, text=True, timeout=timeout)


def launch(batch_name: str, seq_type: str, *, user: str = "", resume_of: dict | None = None) -> dict:
    """Start a prepared batch in a tmux session on this host, or on DGX over SSH.

    Same runner and one-batch guard as the copy-and-paste command; the
    files live in data/jobs/secondary/{batch}/ (shared by both hosts) and
    the pane output is also written to tmux.log there, so the web page can
    show it.
    """
    status = launch_status()
    if not status["can_launch"]:
        raise ValueError(status["reason"])
    via_ssh = status.get("via") == "ssh"
    batch = _validate_sample_id((batch_name or "").strip())
    seq = (seq_type or "").strip().upper()
    if seq not in {"WES", "WGS"}:
        raise ValueError("seq_type must be WES or WGS")
    sheets = [SECONDARY_DGX_SAMPLESHEET_STAGING_ROOT / batch / "samplesheet.csv"]
    if via_ssh:
        sheets.insert(0, SECONDARY_SAMPLESHEET_STAGING_ROOT / batch / "samplesheet.csv")
    sheet = next((p for p in sheets if p.is_file()), None)
    if sheet is None:
        raise FileNotFoundError(f"找不到這批的 samplesheet：{sheets[0]}；請先建立 sample sheet。")
    session = _session(batch)
    if via_ssh:
        # Before any file is rewritten: run.sh may be what a running pane reads.
        _ssh_check(session)
    else:
        running = nextflow_work.running_owner(SECONDARY_DGX_WORK_ROOT)
        if running:
            raise LaunchConflict(f"已有二級批次執行中：{running}；等它結束後再啟動這一批。")
        if _tmux_alive(session):
            raise LaunchConflict(_session_exists_message(session))

    job_dir = SECONDARY_JOBS_DIR / batch
    job_dir.mkdir(parents=True, exist_ok=True)
    # A batch started again under the same name: the old output must not be
    # read as this run's (an old FAILED line would stop the page refreshing).
    for name in ("tmux.log", SCREEN_FILE):
        try:
            os.replace(job_dir / name, job_dir / f"{name}.prev")
        except FileNotFoundError:
            pass
    # Paths as DGX sees them (the job directory is on the shared datalake).
    remote = (lambda p: host_paths.canonical(p)) if via_ssh else str
    guard = job_dir / "guard.py"
    runner = job_dir / "run.sh"
    starter = job_dir / "launch.sh"
    log = remote(job_dir / "tmux.log")
    guard.write_text(Path(nextflow_work.__file__).read_text(encoding="utf-8"), encoding="utf-8")
    runner.write_text(_runner_script(batch, seq), encoding="utf-8")
    guarded_run = shlex.join(["python3", remote(guard), "run-one", str(SECONDARY_DGX_WORK_ROOT),
                              batch, "bash", remote(runner)])
    # A tmux server started from an SSH login keeps that login's
    # environment; set the PATH explicitly so the batch runs the same tools
    # either way: this service's environment here, the DGX service's PATH
    # (its env file) over SSH.  tee keeps the pane output for the web page.
    if via_ssh:
        env = _remote_env()
    else:
        env = {k: os.environ[k] for k in ("PATH", "HOME", "USER", "LANG") if os.environ.get(k)}
    env_lines = "".join(f"export {key}={shlex.quote(value)}\n" for key, value in env.items())
    # Every 5 s, save what the pane shows (with colours) for the web page,
    # also readable from the other host; stops when the session closes.
    screen = shlex.quote(remote(job_dir / SCREEN_FILE))
    target = shlex.quote(f"={session}:")
    snapshot = (
        "( while tmux has-session -t " + shlex.quote(f"={session}") + " 2>/dev/null; do\n"
        f"    tmux capture-pane -p -e -t {target} > {screen}.tmp 2>/dev/null && mv -f {screen}.tmp {screen}\n"
        "    sleep 5\n"
        "  done ) </dev/null >/dev/null 2>&1 &\n")
    where = f"由 {_host() or '?'} 的 NGS-UI 網頁經 SSH 啟動" if via_ssh else "由 NGS-UI 網頁啟動"
    attempt = int((resume_of or {}).get("attempt") or 1) + 1 if resume_of else 1
    if resume_of:
        where += f"，resume 上次失敗的批次（第 {attempt} 次）"
    # The batch writes straight to the pane: a pipe (tee) would make Nextflow
    # drop its colours and progress redraw.  tmux.log gets the start line, the
    # pane history once the batch ends, and the end marker.
    log_q = shlex.quote(log)
    history = (f"tmux capture-pane -p -J -S -{HISTORY_LINES} -t {target} >> {log_q} 2>/dev/null\n")
    starter.write_text(
        "#!/bin/bash\n" + env_lines + snapshot
        + f"echo \"[NGS2] {batch}：{where}（{user or '?'}，$(date '+%F %T')）\" | tee -a {log_q}\n"
        + f"{guarded_run}\n"
        + "status=$?\n"
        + history
        + f"echo \"{END_MARKER}（exit $status，$(date '+%F %T')）\" >> {log_q}\n"
        + "exec bash -i\n", encoding="utf-8")
    info = {
        "batch_name": batch, "seq_type": seq, "session": session,
        "host": SECONDARY_SSH_HOST if via_ssh else _host(),
        "machine": SECONDARY_SSH.rpartition("@")[2] if via_ssh else os.uname().nodename.split(".")[0],
        "user": user, "launched_at": _now(),
        "samplesheet": str(sheet), "output_dir": str(SECONDARY_DGX_OUTPUT_ROOT / batch),
        "attempt": attempt,
    }
    if resume_of:
        info.update(resumed=True, previous_launched_at=resume_of.get("launched_at"))
    if via_ssh:
        info.update(via="ssh", launched_from=_host())
    new_session = shlex.join(["tmux", "new-session", "-d", "-x", str(PANE_WIDTH), "-y", str(PANE_HEIGHT),
                              "-s", session, f"bash {shlex.quote(remote(starter))}"])
    if via_ssh:
        _ssh_run(session, new_session, env)
    else:
        try:
            subprocess.run(shlex.split(new_session), check=True, capture_output=True, text=True, timeout=30)
        except subprocess.CalledProcessError as exc:
            raise RuntimeError(f"tmux 啟動失敗：{(exc.stderr or exc.stdout or '').strip()}") from exc
    tmp = job_dir / ".launch.json.tmp"
    tmp.write_text(json.dumps(info, ensure_ascii=False, indent=2), encoding="utf-8")
    os.replace(tmp, job_dir / "launch.json")
    return {**info, "attach": f"tmux attach -t {session}"}


def _session_exists_message(session: str) -> str:
    return (f"tmux session {session} 已存在；這批可能還在執行，或上次結束後 tmux 視窗還開著"
            f"（在 DGX 終端機 tmux attach -t {session} 查看，輸入 exit 關閉後再啟動）。")


def _ssh_run(session: str, command: str, env: dict, *, stdin: str = "",
             session_conflict: bool = True) -> None:
    """One SSH call to DGX: stop if the session exists (session_conflict), else *command*."""
    exports = "".join(f"export PATH={shlex.quote(v)}; " for k, v in env.items() if k == "PATH")
    check = ("tmux has-session -t " + shlex.quote(f"={session}") + f" 2>/dev/null && exit {_SSH_CONFLICT}; "
             if session_conflict else "")
    script = exports + check + command
    try:
        result = _ssh("bash -c " + shlex.quote(script), stdin=stdin)
    except (OSError, subprocess.SubprocessError) as exc:
        raise RuntimeError(f"SSH 到 {SECONDARY_SSH_HOST}（{SECONDARY_SSH}）失敗：{exc}") from exc
    detail = (result.stderr or result.stdout or "").strip()
    if result.returncode == 0:
        return
    if result.returncode == _RUNNING_CONFLICT:
        raise LaunchConflict(f"已有二級批次執行中：{result.stdout.strip()}；等它結束後再啟動這一批。")
    if result.returncode == _SSH_CONFLICT:
        raise LaunchConflict(_session_exists_message(session))
    if result.returncode == 255:
        raise RuntimeError(f"SSH 到 {SECONDARY_SSH_HOST}（{SECONDARY_SSH}）失敗：{detail}")
    raise RuntimeError(f"在 {SECONDARY_SSH_HOST} 執行失敗（exit {result.returncode}）：{detail}")


def _ssh_check(session: str) -> None:
    """On DGX: no NGS-UI batch running and no tmux session of this batch.

    The guard is sent on stdin (python3 -), so DGX needs nothing deployed.
    """
    _ssh_run(session,
             shlex.join(["python3", "-", "running-owner", str(SECONDARY_DGX_WORK_ROOT)]),
             _remote_env(),
             stdin=Path(nextflow_work.__file__).read_text(encoding="utf-8"))


def _batch_running_text(owner: str, batch: str) -> bool:
    """Whether the one-batch lock text (running_owner) names *batch*."""
    return (owner or "").startswith(f"{batch}（")


def close_launch(batch_name: str, *, user: str = "") -> dict:
    """End the tmux session of a finished web-started batch (here or on DGX).

    Refused while the batch has not finished or still holds the one-batch
    lock: closing the pane would stop Nextflow.
    """
    batch = _validate_sample_id((batch_name or "").strip())
    info = launch_log(batch)
    session = info.get("session") or _session(batch)
    if info.get("closed_at"):
        return {**info, "closed": True, "already": True}
    if not info.get("finished"):
        raise LaunchConflict(f"{batch} 尚未結束，不能關閉 tmux（關閉會中斷 Nextflow）。")
    remote = not info.get("this_host") and (
        info.get("via") == "ssh"
        or (SECONDARY_SSH and info.get("host") == SECONDARY_SSH_HOST))
    if remote:
        if not SECONDARY_SSH:
            raise ValueError(f"這批在 {info.get('host') or 'DGX'} 執行，這台沒有設定 NGS_UI_SECONDARY_SSH。")
        guard_check = (
            "out=$(" + shlex.join(["python3", "-", "running-owner", str(SECONDARY_DGX_WORK_ROOT)]) + "); "
            + "case \"$out\" in " + shlex.quote(f"{batch}（") + "*) printf '%s\\n' \"$out\"; "
            + f"exit {_RUNNING_CONFLICT};; esac; ")
        _ssh_run(session,
                 guard_check + "tmux kill-session -t " + shlex.quote(f"={session}") + " 2>/dev/null; exit 0",
                 _remote_env(), stdin=Path(nextflow_work.__file__).read_text(encoding="utf-8"),
                 session_conflict=False)
    elif info.get("this_host"):
        owner = nextflow_work.running_owner(SECONDARY_DGX_WORK_ROOT)
        if _batch_running_text(owner, batch):
            raise LaunchConflict(f"已有二級批次執行中：{owner}；不能關閉 tmux。")
        subprocess.run(["tmux", "kill-session", "-t", f"={session}"],
                       capture_output=True, text=True, timeout=30)
    else:
        raise ValueError(f"這批在 {info.get('host') or '另一台'} 執行，請在那台的網頁按「完成」。")
    job_dir = SECONDARY_JOBS_DIR / batch
    record = {k: v for k, v in info.items()
              if k not in {"this_host", "session_open", "finished", "log", "screen"}}
    record.update(closed_at=_now(), closed_by=user, closed_from=_host())
    tmp = job_dir / ".launch.json.tmp"
    tmp.write_text(json.dumps(record, ensure_ascii=False, indent=2), encoding="utf-8")
    os.replace(tmp, job_dir / "launch.json")
    return {**info, **record, "session_open": False, "closed": True}


def resume_launch(batch_name: str, *, user: str = "") -> dict:
    """Start a failed web-started batch again with the same samples.

    The runner always uses the batch's own launch and work directories with
    ``nextflow -resume``, so finished tasks are reused.  The old tmux pane is
    closed first (it stays open after a failure), then the batch is launched
    as before.
    """
    status = launch_status()
    if not status["can_launch"]:
        raise ValueError(status["reason"])
    batch = _validate_sample_id((batch_name or "").strip())
    info = launch_log(batch)
    finished = info.get("finished")
    if finished == "done":
        raise LaunchConflict(f"{batch} 上次已完成，不需要 resume。")
    if finished != "failed":
        raise LaunchConflict(f"{batch} 尚未結束，不能 resume（等它結束或失敗後再按）。")
    seq = str(info.get("seq_type") or "").upper()
    if seq not in {"WES", "WGS"}:
        raise ValueError(f"{batch} 的紀錄沒有 WES／WGS，無法 resume；請重新建立 sample sheet 後啟動。")
    if not info.get("closed_at"):
        close_launch(batch, user=user)
    return {**launch(batch, seq, user=user, resume_of=info), "resumed": True}


def _host() -> str:
    try:
        from .. import config
        return config.HOST_ROLE
    except Exception:  # noqa: BLE001 - only a label
        return ""


def launch_log(batch_name: str) -> dict:
    """launch.json, whether the tmux session is open, and the log tail."""
    batch = _validate_sample_id((batch_name or "").strip())
    job_dir = SECONDARY_JOBS_DIR / batch
    try:
        info = json.loads((job_dir / "launch.json").read_text(encoding="utf-8"))
    except (OSError, ValueError):
        raise FileNotFoundError(f"沒有從網頁啟動過 {batch}")
    text = ""
    try:
        with (job_dir / "tmux.log").open("rb") as f:
            f.seek(0, os.SEEK_END)
            size = f.tell()
            f.seek(max(0, size - _LOG_TAIL_BYTES))
            text = f.read().decode("utf-8", "replace")
            if size > _LOG_TAIL_BYTES:
                text = text.split("\n", 1)[-1]
    except OSError:
        pass
    text = _ANSI_RE.sub("", text)
    text = "\n".join(line.rsplit("\r", 1)[-1] for line in text.split("\n"))
    here = info.get("host") == _host()
    session = info.get("session") or _session(batch)
    alive = _tmux_alive(session) if here else None
    if info.get("closed_at"):
        alive = False
    screen = _capture_screen(session, job_dir) if alive else None
    if screen is None:
        try:
            screen = (job_dir / SCREEN_FILE).read_text(encoding="utf-8", errors="replace")
        except OSError:
            screen = ""
    screen = _trim_screen(screen)
    finished = None
    plain_screen = _ANSI_RE.sub("", screen)
    # Only this run's lines: tmux.log of an older launch kept its own end line.
    start = text.rfind(f"[NGS2] {batch}：")
    current = text[start:] if start >= 0 else text
    for line in reversed((current + "\n" + plain_screen).splitlines()):
        if line.startswith("[NGS2] DONE"):
            finished = "done"; break
        if line.startswith("[NGS2] FAILED") or line.startswith("[NGS2] 未啟動"):
            finished = "failed"; break
    if finished:
        _queue_refresh_once(job_dir, info)
    try:
        progress = secondary_progress.estimate(
            info, out_root=SECONDARY_OUTPUT_ROOT, jobs_dir=SECONDARY_JOBS_DIR,
            screen=plain_screen, finished=finished)
    except Exception:  # noqa: BLE001 - the bar is an estimate; never break the log
        progress = None
    return {**info, "this_host": here, "session_open": alive, "finished": finished,
            "log": text, "screen": screen, "progress": progress}


def _queue_refresh_once(job_dir: Path, info: dict) -> None:
    """After a batch ends, rescan the index and the 待分析清單 once per attempt."""
    try:
        # Only batches that just ended (not every old batch after a deploy).
        if datetime.now().timestamp() - (job_dir / "tmux.log").stat().st_mtime > 6 * 3600:
            return
    except OSError:
        return
    marker = job_dir / f".queue_refreshed.{info.get('attempt') or 1}"
    try:
        fd = os.open(marker, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o664)
    except OSError:
        return
    os.close(fd)
    try:
        from . import analysis_queue
        analysis_queue.spawn_refresh(refresh_index=True)
    except Exception:  # noqa: BLE001 - the list is advisory
        pass


ACTIVE_DAYS = 7
FINISHED_SHOWN_SECONDS = 24 * 3600


def active_launches() -> list[dict]:
    """Batches for the topbar: running, or finished but tmux not closed (≤24 h)."""
    items = []
    now = datetime.now(TAIPEI_TZ)
    for info in recent_launches(limit=5):
        if info.get("closed_at"):
            continue
        try:
            when = datetime.strptime(str(info.get("launched_at")), "%Y-%m-%d %H:%M:%S").replace(tzinfo=TAIPEI_TZ)
        except ValueError:
            continue
        if now - when > timedelta(days=ACTIVE_DAYS):
            continue
        try:
            full = launch_log(info["batch_name"])
        except (OSError, ValueError):
            continue
        if full.get("session_open") is False:
            continue
        if full.get("finished"):
            try:
                ended = (SECONDARY_JOBS_DIR / info["batch_name"] / "tmux.log").stat().st_mtime
            except OSError:
                continue
            if now.timestamp() - ended > FINISHED_SHOWN_SECONDS:
                continue
        items.append({key: full.get(key) for key in (
            "batch_name", "seq_type", "host", "attempt", "launched_at", "finished", "progress")})
    return items


def recent_launches(limit: int = 10) -> list[dict]:
    """Batches started from the web page, newest first (launch.json only)."""
    items = []
    try:
        dirs = [d for d in SECONDARY_JOBS_DIR.iterdir() if d.is_dir()]
    except OSError:
        return []
    for d in dirs:
        try:
            info = json.loads((d / "launch.json").read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
        if isinstance(info, dict) and info.get("batch_name"):
            items.append(info)
    items.sort(key=lambda x: str(x.get("launched_at") or ""), reverse=True)
    return items[:limit]


def _trim_screen(text: str) -> str:
    """Only colour codes are kept; trailing blank rows are dropped."""
    text = _SGR_KEEP_RE.sub(lambda m: m.group(0) if m.group(0).endswith("m") else "", text or "")
    lines = text.replace("\r", "").split("\n")
    while lines and not _ANSI_RE.sub("", lines[-1]).strip():
        lines.pop()
    return "\n".join(line.rstrip() for line in lines)


def _capture_screen(session: str, job_dir: Path) -> str | None:
    """What the pane shows now (this host only), saved for the other host.

    A session whose window is not PANE_WIDTH (started before the current
    size, or left at a terminal's size) is resized once nobody is attached,
    then left to follow the next terminal that attaches.
    """
    target = f"={session}:"
    try:
        size = subprocess.run(
            ["tmux", "display", "-p", "-t", target, "#{session_attached} #{window_width}"],
            capture_output=True, text=True, timeout=10)
        attached, _, width = size.stdout.strip().partition(" ")
        if size.returncode == 0 and attached == "0" and width.isdigit() and int(width) != PANE_WIDTH:
            subprocess.run(["tmux", "resize-window", "-t", target,
                            "-x", str(PANE_WIDTH), "-y", str(PANE_HEIGHT)],
                           capture_output=True, timeout=10)
            subprocess.run(["tmux", "set-option", "-w", "-t", target, "window-size", "latest"],
                           capture_output=True, timeout=10)
        out = subprocess.run(["tmux", "capture-pane", "-p", "-e", "-t", target],
                             capture_output=True, text=True, timeout=10)
    except (OSError, subprocess.SubprocessError):
        return None
    if out.returncode != 0:
        return None
    try:
        tmp = job_dir / f".{SCREEN_FILE}.tmp"
        tmp.write_text(out.stdout, encoding="utf-8")
        os.replace(tmp, job_dir / SCREEN_FILE)
    except OSError:
        pass
    return out.stdout


def cleanup_nf_work_command() -> dict:
    """Embed the stdlib guard so DGX2 needs no separately deployed helper."""
    # This path belongs to DGX2; resolve it only on DGX2, not on the UI host.
    root = SECONDARY_DGX_WORK_ROOT
    if not root.is_absolute() or root == root.parent:
        raise ValueError(f"不安全的二級分析 Nextflow work root：{root}")
    source = Path(nextflow_work.__file__).read_text(encoding="utf-8")
    command = shlex.join(['python3', '-c', source, 'cleanup', str(root),
                          str(SECONDARY_DGX_OUTPUT_ROOT)])
    return {"path": str(root), "command": command}


def create_samplesheet(seq_type: str, samples: list[dict], batch_name: str = "") -> dict:
    seq = (seq_type or "").strip().upper()
    if seq not in {"WES", "WGS"}:
        raise ValueError("seq_type must be WES or WGS")
    if not samples:
        raise ValueError("samples must be a non-empty list")
    normalized = [_normalize_sample(s, seq) for s in samples]
    batch = (batch_name or "").strip() or suggest_batch_name(seq, normalized)
    _validate_sample_id(batch)

    output_dir = SECONDARY_OUTPUT_ROOT / batch
    staging_dir = SECONDARY_SAMPLESHEET_STAGING_ROOT / batch
    staging_dir.mkdir(parents=True, exist_ok=True)
    try:
        staging_dir.chmod(0o755)
    except OSError:
        pass

    has_lane = seq == "WGS" or any(s.get("lane") for s in normalized)
    fields = ["sample", "fastq_1", "fastq_2", "sex"] + (["lane"] if has_lane else [])
    sheet_rows: list[tuple[dict, dict | None]] = []
    for sample in normalized:
        if seq == "WGS":
            sheet_rows.extend((sample, lane) for lane in sample["lanes"])
        else:
            sheet_rows.append((sample, None))
    sheet = staging_dir / "samplesheet.csv"
    with sheet.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        for sample, lane_payload in sheet_rows:
            row = {
                "sample": sample["sample_id"],
                "fastq_1": _server_path_to_dgx((lane_payload or sample)["fastq_1"]),
                "fastq_2": _server_path_to_dgx((lane_payload or sample)["fastq_2"]),
                "sex": sample["sex"] if sample["sex"] in {"male", "female", "unknown"} else "unknown",
            }
            if has_lane:
                row["lane"] = (lane_payload or sample).get("lane", "")
            writer.writerow(row)
    try:
        sheet.chmod(0o644)
    except OSError:
        pass

    dgx_output_dir = str(SECONDARY_DGX_OUTPUT_ROOT / batch)
    warnings = []
    # Readable only where the DGX work root is (the DGX web page).
    running = nextflow_work.running_owner(SECONDARY_DGX_WORK_ROOT)
    if running:
        warnings.append(f"DGX 目前有二級批次執行中：{running}。一次只跑一批，這批的啟動指令會停止，請等那批結束再貼上。")
    return {
        "batch_name": batch,
        "seq_type": seq,
        "sample_count": len(normalized),
        "samplesheet_row_count": len(sheet_rows),
        "samplesheet_path": str(sheet),
        "staged_samplesheet_path": str(sheet),
        "output_dir": str(output_dir),
        "dgx_output_dir": dgx_output_dir,
        "dgx_staged_samplesheet_path": str(SECONDARY_DGX_SAMPLESHEET_STAGING_ROOT / batch / "samplesheet.csv"),
        "tmux_session": f"ngs2_{batch}",
        **launch_status(),
        "qc_report_path": f"{dgx_output_dir}/pipeline_info/report_summary.csv" if seq == "WES" else None,
        "command": _launch_command(batch, seq),
        "warnings": warnings,
    }
