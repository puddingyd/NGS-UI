"""待分析清單：NCKUH WES cases that still need a secondary or tertiary run.

Same scope and file rules as the CNV in-house frequency
(:mod:`cnv_recurrence`, ``scripts/update_cnv_recurrence.py``): sample ID
YYW／YYWE, not a ``…T`` test sample; the secondary analysis must be newer than
the alt-aware BWA fix (:data:`cnv_recurrence.SINCE`) and have a gCNV VCF made
from that BAM; the tertiary SNV and CNV tables must be newer than the secondary
outputs they were built from.

* Secondary list: FASTQ without a secondary result, or the newest secondary
  folder older than the fix / without SNV VCF / without gCNV / gCNV older than
  the BAM.  Each row carries the newest FASTQ pair so the 二級 modal can add it
  to a batch.
* Tertiary list (only cases whose secondary is fine): no NCKUH tertiary yet,
  tertiary built from an older secondary folder, no CNV table, or the tertiary
  tables older than the secondary outputs.  Each row carries the in-house VCF
  row the 三級 modal uses.
* Duplicates: every sample with two or more secondary folders, which tertiary
  output uses each one (that folder cannot be deleted), and a deletion script
  the user runs with sudo on DGM／DGX (:func:`delete_command`).

The FASTQ, BAM and VCF lists come from the shared file index
(:mod:`file_index`); this module only stats the few files it needs and reads
the tertiary ``pipeline_source.json`` markers.  The result is cached in
``DATA_ROOT/analysis_queue.json`` and refreshed after every secondary or
tertiary run, by the daily file-index timer, and from the modal's 更新 button.
"""
from __future__ import annotations

import fcntl
import json
import os
import tempfile
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from pathlib import Path

from .. import config
from . import cnv_recurrence, host_paths
from .acmg_engine import recurrence as snv_recurrence

SCHEMA = 1
STALE_SECONDS = 26 * 3600
WORKERS = 16
RECENT_MINUTES = 60
TAIPEI = cnv_recurrence.TAIPEI

_REFRESH_LOCK = threading.Lock()
_BACKGROUND = {"running": False}


def cache_path() -> Path:
    return Path(config.DATA_ROOT) / "analysis_queue.json"


def in_scope(sample_id: str) -> bool:
    sid = str(sample_id or "")
    return snv_recurrence.is_wes_sample_id(sid) and not snv_recurrence.is_test_sample(sid)


def _text_time(value: float | None) -> str:
    if not value:
        return ""
    return datetime.fromtimestamp(value, TAIPEI).strftime("%Y-%m-%d %H:%M")


def _mtime(path: Path) -> float | None:
    try:
        return path.stat().st_mtime
    except OSError:
        return None


def _within(path: Path, roots) -> bool:
    text = host_paths.canonical(str(path))
    for root in roots:
        base = host_paths.canonical(str(root)).rstrip("/")
        if text == base or text.startswith(base + "/"):
            return True
    return False


# ── inputs ───────────────────────────────────────────────────────────────
def _index_inputs():
    """(FASTQ rows by sample, in-house VCF rows by path, secondary folders by name)."""
    from . import file_index
    secondary = file_index.load_view("secondary") or {}
    tertiary = file_index.load_view("tertiary") or {}
    fastq: dict[str, list[dict]] = {}
    for row in secondary.get("wes") or []:
        fastq.setdefault(str(row.get("sample_id") or ""), []).append(row)
    vcf_rows = {}
    folders: dict[str, set[str]] = {}
    for row in tertiary.get("inhouse") or []:
        path = str(row.get("path") or "")
        if not path:
            continue
        vcf_rows[host_paths.canonical(path)] = row
        sample_dir = Path(row.get("sample_dir") or Path(path).parents[1])
        folders.setdefault(sample_dir.name, set()).add(str(sample_dir))
    # BAM-only folders (secondary stopped before the SNV VCF) are only in the
    # per-sample inventory.
    roots = file_index.data_roots()
    secondary_roots = list(roots.get("inhouse") or []) + list(roots.get("inhouse_bam") or [])
    try:
        with file_index.connection() as db:
            for (payload,) in db.execute("SELECT payload FROM samples"):
                try:
                    item = json.loads(payload)
                except ValueError:
                    continue
                for entry in item.get("bam") or []:
                    path = Path(str(entry.get("path") or ""))
                    if path.parent.name != "02_alignment" or not path.name.endswith(".aligned.sorted.bam"):
                        continue
                    if not _within(path, secondary_roots):
                        continue
                    sample_dir = path.parents[1]
                    folders.setdefault(sample_dir.name, set()).add(str(sample_dir))
    except Exception:  # noqa: BLE001 - an old or missing index only loses BAM-only folders
        pass
    meta = file_index.metadata() or {}
    return fastq, vcf_rows, folders, meta


def _folder_record(path: str) -> dict:
    folder = Path(path)
    sid = folder.name
    bam = folder / "02_alignment" / f"{sid}.aligned.sorted.bam"
    vcf = folder / "04_snv_indel" / f"{sid}.ensemble.fixed.vcf.gz"
    gcnv = folder / "05_cnv_sv" / f"{sid}.gcnv.vcf.gz"
    record = {
        "path": host_paths.canonical(str(folder)),
        "local_path": str(folder),
        "batch": folder.parent.name,
        "sample_id": sid,
        "bam_mtime": _mtime(bam),
        "vcf_mtime": _mtime(vcf),
        "gcnv_mtime": _mtime(gcnv),
        "folder_mtime": _mtime(folder),
        "vcf_path": str(vcf),
    }
    record["analyzed"] = record["bam_mtime"] or record["vcf_mtime"]
    record["exists"] = record["folder_mtime"] is not None
    return record


def _tertiary_record(folder: Path) -> dict | None:
    name = folder.name
    post = folder / "08_postprocessing"
    source = cnv_recurrence._load_json(cnv_recurrence._scoped(post, name, "pipeline_source.json"))
    if not source:
        return None
    pipeline = cnv_recurrence._pipeline_type(source, name)
    source_id = str(source.get("source_sample_id") or "").strip() or snv_recurrence.base_sample_id(name)
    vcf = str(source.get("source_vcf_path") or "").strip()
    record = {
        "ui_sample_id": name,
        "source_sample_id": source_id,
        "pipeline_type": pipeline,
        "source_vcf_path": host_paths.canonical(vcf) if vcf else "",
        "annotated_at": source.get("annotated_at") or "",
    }
    if pipeline != "dragen" and in_scope(source_id):
        acmg = folder / "03_acmg" / f"{source_id}.snv_indel.acmg.tsv"
        cnv = cnv_recurrence._find_cnv_tsv(folder, source_id, name)
        record["acmg_mtime"] = _mtime(acmg)
        record["cnv_mtime"] = _mtime(cnv) if cnv else None
    return record


def _tertiary_records() -> list[dict]:
    root = Path(config.PIPELINE_OUT_ROOT)
    try:
        folders = [Path(entry.path) for entry in os.scandir(root)
                   if not entry.name.startswith((".", "_")) and entry.is_dir(follow_symlinks=False)]
    except OSError:
        return []
    with ThreadPoolExecutor(max_workers=WORKERS) as pool:
        return [r for r in pool.map(_tertiary_record, folders) if r]


# ── scan ─────────────────────────────────────────────────────────────────
REASON_NO_SECONDARY = "有 FASTQ，還沒有二級結果"
REASON_INCOMPLETE = "二級未完成"
REASON_BEFORE_FIX = "二級早於 alt-aware 修正"
# Reason texts written by earlier versions (still in an old cache file).
_OLD_REASONS = {
    "二級沒有完成（沒有 SNV VCF）": REASON_INCOMPLETE,
    "二級沒有 gCNV": REASON_INCOMPLETE,
    "gCNV 早於 BAM": REASON_INCOMPLETE,
}


def _secondary_reason(latest: dict | None, since: float) -> str:
    """No SNV VCF, no gCNV, or a gCNV older than the BAM all count as 二級未完成."""
    if latest is None:
        return REASON_NO_SECONDARY
    if latest["vcf_mtime"] is None:
        return REASON_INCOMPLETE
    if (latest["analyzed"] or 0) < since:
        return REASON_BEFORE_FIX
    if latest["gcnv_mtime"] is None:
        return REASON_INCOMPLETE
    if latest["bam_mtime"] is not None and latest["gcnv_mtime"] < latest["bam_mtime"]:
        return REASON_INCOMPLETE
    return ""


def _tertiary_reason(latest: dict, tertiary: dict | None) -> str:
    if tertiary is None:
        return "已跑二級，還沒跑三級"
    if tertiary["source_vcf_path"] and tertiary["source_vcf_path"] != host_paths.canonical(latest["vcf_path"]):
        return "三級用的是較舊的二級"
    if tertiary.get("cnv_mtime") is None:
        return "三級沒有 CNV 結果"
    if (tertiary.get("acmg_mtime") or 0) < (latest["vcf_mtime"] or 0) or tertiary["cnv_mtime"] < (latest["gcnv_mtime"] or 0):
        return "三級早於二級"
    return ""


def _pick_tertiary(sample: str, candidates: list[dict], latest: dict) -> dict | None:
    if not candidates:
        return None
    target = host_paths.canonical(latest["vcf_path"])

    def rank(item):
        return (item["source_vcf_path"] == target,
                item["ui_sample_id"] == f"{sample}-nckuh",
                str(item.get("annotated_at") or ""))
    return max(candidates, key=rank)


def _vcf_row(latest: dict, vcf_rows: dict) -> dict:
    row = vcf_rows.get(host_paths.canonical(latest["vcf_path"]))
    if row:
        return {**row, "seq_type": "WES", "seq_type_inferred_by": "analysis_queue"}
    folder = Path(latest["local_path"])
    mito = folder / "07_mitochondria" / f"{folder.name}.mito.vcf.gz"
    return {
        "path": latest["vcf_path"], "sample_id": folder.name, "sample_dir": str(folder),
        "input_dir": str(folder), "batch_dir": str(folder.parent), "run": folder.parent.name,
        "mito_vcf": str(mito) if mito.is_file() else "", "seq_type": "WES",
        "seq_type_inferred_by": "analysis_queue", "size": 0, "mtime": latest["vcf_mtime"] or 0,
    }


def _fastq_row(rows: list[dict]) -> dict | None:
    if not rows:
        return None
    # The index is already newest run first.
    row = rows[0]
    return {**row, "seq_type": "WES"}


def _times(record: dict | None) -> dict:
    if not record:
        return {}
    return {"bam": _text_time(record.get("bam_mtime")), "vcf": _text_time(record.get("vcf_mtime")),
            "gcnv": _text_time(record.get("gcnv_mtime"))}


def scan(since: float | None = None) -> dict:
    since = cnv_recurrence.SINCE if since is None else since
    started = time.monotonic()
    fastq, vcf_rows, folder_paths, index_meta = _index_inputs()
    tertiary = _tertiary_records()
    by_source: dict[str, list[dict]] = {}
    for item in tertiary:
        if item["pipeline_type"] != "dragen":
            by_source.setdefault(item["source_sample_id"], []).append(item)

    wanted = {name for name in folder_paths if in_scope(name) or len(folder_paths[name]) > 1}
    paths = sorted({p for name in wanted for p in folder_paths[name]})
    with ThreadPoolExecutor(max_workers=WORKERS) as pool:
        records = {r["local_path"]: r for r in pool.map(_folder_record, paths)}
    folders = {name: [records[p] for p in sorted(folder_paths[name]) if records[p]["exists"]]
               for name in wanted}

    secondary_rows, tertiary_rows = [], []
    for sample in sorted({s for s in fastq if in_scope(s)} | {s for s in folders if in_scope(s)}):
        items = folders.get(sample) or []
        latest = max(items, key=lambda r: (r["analyzed"] or 0, r["path"])) if items else None
        fastq_row = _fastq_row(fastq.get(sample) or [])
        reason = _secondary_reason(latest, since)
        if reason:
            secondary_rows.append({
                "sample_id": sample, "reason": reason, "reagent": cnv_recurrence.reagent_group(sample),
                "fastq": fastq_row, "fastq_run": (fastq_row or {}).get("run", ""),
                "batch": (latest or {}).get("batch", ""), "folder": (latest or {}).get("path", ""),
                "times": _times(latest),
            })
            continue
        current = _pick_tertiary(sample, by_source.get(sample) or [], latest)
        reason = _tertiary_reason(latest, current)
        if reason:
            tertiary_rows.append({
                "sample_id": sample, "reason": reason, "reagent": cnv_recurrence.reagent_group(sample),
                "ui_sample_id": (current or {}).get("ui_sample_id") or f"{sample}-nckuh",
                "batch": latest["batch"], "folder": latest["path"], "vcf": _vcf_row(latest, vcf_rows),
                "times": {**_times(latest),
                          "tertiary_snv": _text_time((current or {}).get("acmg_mtime")),
                          "tertiary_cnv": _text_time((current or {}).get("cnv_mtime"))},
            })

    used_by: dict[str, list[str]] = {}
    for item in tertiary:
        vcf = item["source_vcf_path"]
        if vcf:
            folder = str(Path(vcf).parents[1]) if Path(vcf).parent.name == "04_snv_indel" else str(Path(vcf).parent)
            used_by.setdefault(folder, []).append(item["ui_sample_id"])
    duplicates = []
    for sample in sorted(folders):
        items = folders[sample]
        if len(items) < 2:
            continue
        latest = max(items, key=lambda r: (r["analyzed"] or r["folder_mtime"] or 0, r["path"]))
        rows = []
        for record in sorted(items, key=lambda r: (r["analyzed"] or r["folder_mtime"] or 0), reverse=True):
            rows.append({
                "path": record["path"], "batch": record["batch"],
                "used_by": sorted(used_by.get(record["path"], [])),
                "latest": record is latest,
                "times": {**_times(record), "folder": _text_time(record["folder_mtime"])},
            })
        duplicates.append({"sample_id": sample, "folders": rows})

    return {
        "schema": SCHEMA,
        "updated_at": datetime.now(TAIPEI).strftime("%Y-%m-%d %H:%M:%S"),
        "updated_at_ts": time.time(),
        "since": _text_time(since),
        "index_updated_at": index_meta.get("updated_at", ""),
        "scan_seconds": round(time.monotonic() - started, 2),
        "secondary": secondary_rows,
        "tertiary": tertiary_rows,
        "duplicates": duplicates,
    }


# ── cache ────────────────────────────────────────────────────────────────
def load() -> dict | None:
    try:
        data = json.loads(cache_path().read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    return data if isinstance(data, dict) and data.get("schema") == SCHEMA else None


def _write(data: dict) -> None:
    path = cache_path()
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(prefix=".analysis_queue.", suffix=".json", dir=path.parent)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            json.dump(data, handle, ensure_ascii=False)
        os.chmod(tmp, 0o664)
        os.replace(tmp, path)
    finally:
        Path(tmp).unlink(missing_ok=True)


def refresh() -> dict:
    """Rescan and publish; concurrent callers in any process run one after another."""
    path = cache_path()
    path.parent.mkdir(parents=True, exist_ok=True)
    with _REFRESH_LOCK, open(path.with_suffix(".lock"), "a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        data = scan()
        _write(data)
        return data


def stale(data: dict | None) -> bool:
    return not data or time.time() - float(data.get("updated_at_ts") or 0) > STALE_SECONDS


def refresh_in_background(*, refresh_index: bool = False) -> bool:
    """Start one background refresh (optionally rescanning the file index first)."""
    with _REFRESH_LOCK:
        if _BACKGROUND["running"]:
            return False
        _BACKGROUND["running"] = True

    def run():
        try:
            if refresh_index:
                from . import file_index
                file_index.refresh(force=True)
            refresh()
        except Exception as exc:  # noqa: BLE001 - the list is advisory
            print(f"[analysis-queue] refresh failed: {exc}", flush=True)
        finally:
            _BACKGROUND["running"] = False

    threading.Thread(target=run, name="analysis-queue-refresh", daemon=True).start()
    return True


def is_refreshing() -> bool:
    return bool(_BACKGROUND["running"])


def auto_enabled() -> bool:
    return os.environ.get("NGS_UI_ANALYSIS_QUEUE_AUTO", "1").strip() != "0"


def spawn_refresh(*, refresh_index: bool = False) -> bool:
    """Refresh in a detached process (survives the caller: worker or web)."""
    if not auto_enabled():
        return False
    import subprocess
    import sys
    repo = Path(__file__).resolve().parents[3]
    cmd = [sys.executable, "-m", "app.workers.analysis_queue_update"]
    if refresh_index:
        cmd.append("--index")
    env = dict(os.environ)
    env.setdefault("PYTHONPATH", str(repo / "backend"))
    log = Path(config.DATA_ROOT) / "analysis_queue.log"
    try:
        log.parent.mkdir(parents=True, exist_ok=True)
        with open(log, "a", encoding="utf-8") as handle:
            subprocess.Popen(cmd, stdout=handle, stderr=subprocess.STDOUT, cwd=str(repo),
                             env=env, start_new_session=True, stdin=subprocess.DEVNULL)
    except OSError:
        return False
    return True


# ── what is running now ──────────────────────────────────────────────────
def _running_secondary() -> set[str]:
    from . import secondary_analysis
    out: set[str] = set()
    try:
        launches = secondary_analysis.active_launches()
    except Exception:  # noqa: BLE001
        return out
    for item in launches:
        if item.get("finished"):
            continue
        sheet = Path(config.SECONDARY_SAMPLESHEET_STAGING_ROOT) / str(item.get("batch_name") or "") / "samplesheet.csv"
        try:
            lines = sheet.read_text(encoding="utf-8").splitlines()
        except OSError:
            continue
        header = lines[0].split(",") if lines else []
        if "sample" not in header:
            continue
        col = header.index("sample")
        for line in lines[1:]:
            cells = line.split(",")
            if col < len(cells) and cells[col].strip():
                out.add(cells[col].strip())
    return out


def _running_tertiary() -> set[str]:
    from . import dragen_jobs
    try:
        return {str(s) for s in dragen_jobs.active_sample_ids()}
    except Exception:  # noqa: BLE001
        return set()


def view(data: dict) -> dict:
    """The cached lists plus which samples are being analysed right now."""
    secondary_running = _running_secondary()
    tertiary_running = _running_tertiary()
    out = dict(data)
    out["secondary"] = [{**row, "reason": _OLD_REASONS.get(row.get("reason"), row.get("reason")),
                         "running": row["sample_id"] in secondary_running}
                        for row in data.get("secondary") or []]
    out["tertiary"] = [{**row, "running": bool({row["sample_id"], row["ui_sample_id"]} & tertiary_running)}
                       for row in data.get("tertiary") or []]
    out["refreshing"] = is_refreshing()
    return out


# ── delete duplicate secondary folders ───────────────────────────────────
class DeleteRefused(ValueError):
    pass


def secondary_roots() -> list[str]:
    from . import file_index
    roots = file_index.data_roots()
    return sorted({host_paths.canonical(str(p)) for p in
                   list(roots.get("inhouse") or []) + list(roots.get("inhouse_bam") or [])})


def plan_delete(paths: list[str], data: dict | None = None) -> list[dict]:
    """Validate the selection against the cached duplicate list."""
    data = data if data is not None else load()
    if not data:
        raise DeleteRefused("還沒有重複二級清單，請先更新")
    selected = {host_paths.canonical(str(p)) for p in paths if str(p).strip()}
    if not selected:
        raise DeleteRefused("請先勾選要刪除的資料夾")
    by_path = {}
    for group in data.get("duplicates") or []:
        for folder in group["folders"]:
            by_path[folder["path"]] = (group, folder)
    plan = []
    for path in sorted(selected):
        if path not in by_path:
            raise DeleteRefused(f"不在重複二級清單內：{path}")
        group, folder = by_path[path]
        if folder["used_by"]:
            raise DeleteRefused(f"{path} 是三級 {', '.join(folder['used_by'])} 使用的二級，不能刪除")
        plan.append({"sample_id": group["sample_id"], "path": path, "batch": folder["batch"]})
    for group in data.get("duplicates") or []:
        kept = [f for f in group["folders"] if f["path"] not in selected]
        if any(f["path"] in selected for f in group["folders"]) and not kept:
            raise DeleteRefused(f"{group['sample_id']} 的二級資料夾不能全部刪除")
    return plan


DELETE_SCRIPT = r'''
import json, os, re, shutil, subprocess, sys, time
from pathlib import Path

PLAN = json.loads(r"""__PLAN__""")
MOUNTS = [("/home/datalake_Intermediate", "/datalake_Intermediate"), ("/home/datalake_Raw", "/datalake_Raw/datalake_Raw")]


def variants(text):
    out = [text]
    for a, b in MOUNTS:
        for old, new in ((a, b), (b, a)):
            if text == old or text.startswith(old + "/"):
                out.append(new + text[len(old):])
    return out


def local(text):
    for v in variants(text):
        if os.path.exists(v):
            return Path(v)
    return None


def canonical(text):
    for a, b in MOUNTS:
        if text == a or text.startswith(a + "/"):
            return b + text[len(a):]
    return text


def within(path, root):
    path, root = str(path), str(root).rstrip("/")
    return path == root or path.startswith(root + "/")


def stop(message):
    print("未刪除：" + message)
    sys.exit(1)


if os.geteuid() != 0:
    stop("請用 sudo 執行（例如 sudo python3 - <<...）")
if not getattr(shutil.rmtree, "avoids_symlink_attacks", False):
    stop("這個 Python 的 rmtree 不安全，請換 python3.8 以上")

roots = [r for r in (local(x) for x in PLAN["secondary_roots"]) if r]
tertiary_root = next((r for r in (local(x) for x in PLAN["tertiary_roots"]) if r), None)
if not roots or tertiary_root is None:
    stop("這台看不到二級或三級資料根")
mountinfo = Path("/proc/self/mountinfo").read_text() if Path("/proc/self/mountinfo").exists() else ""
mount_points = [re.sub(r"\\([0-7]{3})", lambda m: chr(int(m.group(1), 8)), line.split()[4]) for line in mountinfo.splitlines()]

# Which secondary folders the tertiary outputs use now (re-read on this host).
used = {}
for entry in os.scandir(str(tertiary_root)):
    if entry.name.startswith(".") or not entry.is_dir(follow_symlinks=False):
        continue
    post = Path(entry.path) / "08_postprocessing"
    for name in (entry.name + ".pipeline_source.json", "pipeline_source.json"):
        marker = post / name
        if marker.is_file():
            try:
                data = json.loads(marker.read_text(encoding="utf-8"))
            except (OSError, ValueError):
                stop("讀不到 " + str(marker))
            for key in ("source_vcf_path", "source_path"):
                value = data.get(key)
                if isinstance(value, str) and value.startswith("/"):
                    used.setdefault(canonical(value), set()).add(entry.name)
            break

targets = []
for item in PLAN["targets"]:
    path = local(item["path"])
    if path is None:
        print("已不存在，略過：" + item["path"])
        continue
    if path.is_symlink() or not path.is_dir():
        stop("不是資料夾：" + str(path))
    root = next((r for r in roots if within(path, r)), None)
    if root is None or len(path.relative_to(root).parts) != 2:
        stop("不是 <二級根>/<批次>/<檢體> 資料夾：" + str(path))
    if path.name != item["sample_id"]:
        stop("資料夾名稱與檢體不符：" + str(path))
    if any(within(m, path) for m in mount_points) or os.path.ismount(str(path)):
        stop("資料夾內有掛載點：" + str(path))
    users = sorted({u for ref, names in used.items() if within(ref, canonical(str(path))) for u in names})
    if users:
        stop(str(path) + " 是三級 " + ", ".join(users) + " 使用的二級")
    others = [local(p) for p in item["keep"]]
    if not any(o is not None and o.is_dir() for o in others):
        stop(item["sample_id"] + " 沒有其他二級資料夾，不刪最後一份")
    newest = max(p.stat().st_mtime for p in [path] + [Path(d) for d, _, _ in os.walk(str(path))][:200])
    if time.time() - newest < PLAN["recent_minutes"] * 60:
        stop(str(path) + " 在 " + str(PLAN["recent_minutes"]) + " 分鐘內有變動，可能還在寫入")
    ps = subprocess.run(["ps", "-e", "-ww", "-o", "pid=,args="], capture_output=True, text=True).stdout
    mine = {os.getpid(), os.getppid()}
    ps = "\n".join(line for line in ps.splitlines()
                    if line.split(None, 1) and line.split(None, 1)[0].isdigit() and int(line.split(None, 1)[0]) not in mine)
    if any(v in ps for v in variants(canonical(str(path)))):
        stop("有程式正在使用 " + str(path))
    targets.append(path)

if not targets:
    stop("沒有要刪的資料夾")
print("")
print("將永久刪除以下 %d 個二級資料夾（不會進垃圾桶）：" % len(targets))
for path in targets:
    print("  " + str(path))
try:
    with open("/dev/tty") as tty:
        sys.stdout.write("輸入 DELETE 確認刪除，其他輸入或 Enter 一律不刪：")
        sys.stdout.flush()
        answer = tty.readline().strip()
except OSError:
    stop("沒有終端機可以確認")
if answer != "DELETE":
    stop("沒有輸入 DELETE")
for path in targets:
    shutil.rmtree(str(path))
    print("已刪除 " + str(path))
print("完成。請到網頁按「更新」重新整理清單。")
'''


def delete_command(paths: list[str], data: dict | None = None) -> dict:
    data = data if data is not None else load()
    plan = plan_delete(paths, data)
    groups = {g["sample_id"]: g for g in (data or {}).get("duplicates") or []}
    selected = {item["path"] for item in plan}
    targets = []
    for item in plan:
        keep = [f["path"] for f in groups[item["sample_id"]]["folders"] if f["path"] not in selected]
        targets.append({**item, "keep": keep})
    payload = {
        "secondary_roots": secondary_roots(),
        "tertiary_roots": [host_paths.canonical(str(config.PIPELINE_OUT_ROOT))],
        "recent_minutes": RECENT_MINUTES,
        "targets": targets,
    }
    script = DELETE_SCRIPT.replace("__PLAN__", json.dumps(payload, ensure_ascii=False, indent=1))
    command = "sudo python3 - <<'NGSUI_DELETE_SECONDARY'\n" + script.strip() + "\nNGSUI_DELETE_SECONDARY\n"
    return {"command": command, "targets": plan}
