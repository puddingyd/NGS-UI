"""Per-host location settings (settings page): platform reference and Nextflow
work root of each host, stored in ``DATA_ROOT/host_settings.json``.

Reading lives in ``app.default_paths`` (standard library, shared with workers
and scripts); this module writes the file, keeps the change history and checks
a host's locations.  Writes are serialised with a lock file and replace the
file atomically; ``revision`` guards against two pages saving over each other.
"""
from __future__ import annotations

import fcntl
import hashlib
import json
import os
import re
import tempfile
import time
from contextlib import contextmanager
from pathlib import Path

from .. import default_paths
from . import storage

MACHINE_RE = re.compile(r"^[a-z0-9][a-z0-9.-]{0,63}$")
HISTORY_LIMIT = 200
LABELS = {"ref_dir": "平台 reference", "nf_work_root": "Nextflow 工作目錄"}
PRS_LOCK_SHA256 = "a3b2bb7a52762d3232cd7e72040b26470c882e5afce66d8e574edc9faeda1083"

# Command lines that mean a job is running on this host; changing this host's
# locations is refused meanwhile (the service and the RQ worker do not match).
JOB_PATTERNS = ("dragen_run", "postprocess_batch", "run_stopgaps", "somatic_run", "hla_run", "prs_run",
                "pgx_reannotate", "build_engine_results", "hpo_update", "litvar2_update",
                "update_clinvar_latest", "exomiser-cli", "lirical-cli", "nextflow")

# What check() looks for below ref_dir/ngs_ui (label, relative path, required).
RESOURCES = (
    ("GeneBe 主資料庫", "genebe/genebe_hg38.tsv.gz", True),
    ("GPN-MSA", "gpn_msa/scores.tsv.bgz", True),
    ("SpliceAI SNV", "spliceai/spliceai_scores.raw.snv.hg38.vcf.gz", True),
    ("SpliceAI indel", "spliceai/spliceai_scores.raw.indel.hg38.vcf.gz", True),
    ("院內 AF", "inhouse_af/inhouse_af.hg38.vcf.gz", True),
    ("ACMG 參考表", "acmg_refs/acmg_refs.sqlite", True),
    ("ClinVar latest", "clinvar_latest/clinvar_latest.sqlite", True),
    ("LitVar2", "litvar2/litvar2.sqlite", False),
    ("GIAB stratification", "giab_stratification/strata_manifest.json", True),
    ("MANE summary", "MANE.GRCh38.v1.5.summary.txt.gz", True),
    ("CDS candidate BED", "cds_combined.bed", True),
    ("GPN-Star M", "gpn_star/manifest.json", False),
    ("GPN-Star V", "gpn_star/manifest.v.json", False),
    ("Exomiser", "exomiser-cli-14.1.0", False),
    ("LIRICAL", "lirical-cli-2.2.1", False),
    ("HLA 資料庫（T1K）", "hla/hla_dna_seq.fa", False),
    ("PRS CHD 風險參數", "prs/tw_chd_v1/bundle.json", False),
    ("PRS 六疾病模型", "prs/multi_v1/manifest.json", False),
)
PRS_RESOURCES = (
    ("PRS model lock", "pipeline/PGS004879_integrated_v2/method2_model_lock.json"),
    ("PRS Method2 模型", "sensitivity/canonical_v0/PGS004879_modelA_v0.score.tsv"),
    ("PRS 原始 scorefile", "resources/scorefiles/PGS004879_hmPOS_GRCh38.txt.gz"),
    ("PRS reference panel", "resources/reference_panels"),
    ("PRS dbSNP", "resources/dbsnp157/GCF_000001405.40.gz"),
    ("PRS 容器", "resources/containers"),
    ("PRS Nextflow 設定", "resources/config/pgsc_calc_local.config"),
)


class SettingsError(ValueError):
    """Rejected change (shown to the user)."""


class Conflict(SettingsError):
    """The file changed since the page loaded it."""


def _lock_path() -> Path:
    return default_paths.settings_path().with_suffix(".lock")


@contextmanager
def _locked():
    path = _lock_path()
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "a+") as handle:
        fcntl.flock(handle, fcntl.LOCK_EX)
        try:
            yield
        finally:
            fcntl.flock(handle, fcntl.LOCK_UN)


def _write(data: dict) -> None:
    path = default_paths.settings_path()
    fd, tmp = tempfile.mkstemp(prefix=f".{path.name}.", suffix=".tmp", dir=path.parent)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            json.dump(data, handle, ensure_ascii=False, indent=2)
            handle.write("\n")
            handle.flush()
            os.fsync(handle.fileno())
        os.chmod(tmp, 0o664)
        os.replace(tmp, path)
    except BaseException:
        Path(tmp).unlink(missing_ok=True)
        raise
    default_paths.clear_cache()


def _fresh() -> dict:
    data = json.loads(json.dumps(default_paths.load_settings(fresh=True)))
    data.setdefault("hosts", {})
    data.setdefault("history", [])
    data["schema"] = default_paths.SETTINGS_SCHEMA
    data["revision"] = int(data.get("revision") or 0)
    return data


def _now() -> str:
    return time.strftime("%Y-%m-%d %H:%M:%S")


def register_this_host() -> None:
    """At startup with an explicit NGS_UI_HOST: create this host's entry from
    the locations in force (so the page shows them) and record the machine
    name (so scripts started by hand find their host)."""
    if not (os.environ.get("NGS_UI_HOST") or "").strip():
        return
    host = default_paths.host_name()
    machine = default_paths.machine_name()
    entry = default_paths.host_entry(host)
    if entry.get("machine") == machine and all(entry.get(f) for f in default_paths.FIELDS):
        return
    with _locked():
        data = _fresh()
        entry = data["hosts"].setdefault(host, {})
        changed = False
        if not entry.get("ref_dir"):
            entry["ref_dir"] = str(default_paths.ref_dir())
            changed = True
        if not entry.get("nf_work_root"):
            entry["nf_work_root"] = str(default_paths.nf_work_root())
            changed = True
        if entry.get("machine") != machine:
            entry["machine"] = machine
            changed = True
        if changed:
            data["revision"] += 1
            data["history"].append({"time": _now(), "user": "(啟動)", "host": host,
                                    "field": "register", "old": "", "new": machine})
            data["history"] = data["history"][-HISTORY_LIMIT:]
            _write(data)


def running_jobs() -> list[str]:
    """Job processes on this machine (any user)."""
    hits = []
    own = {os.getpid(), os.getppid()}
    try:
        procs = list(Path("/proc").iterdir())
    except OSError:
        return hits
    for proc in procs:
        if not proc.name.isdigit() or int(proc.name) in own:
            continue
        try:
            argv = (proc / "cmdline").read_bytes().split(b"\0")
        except OSError:
            continue
        cmd = " ".join(a.decode(errors="replace") for a in argv if a)
        if any(p in cmd for p in JOB_PATTERNS) and "uvicorn" not in cmd and "rq worker" not in cmd:
            hits.append(cmd[:160])
    return hits


def view() -> dict:
    """Everything the settings page shows."""
    data = default_paths.load_settings(fresh=True)
    current = default_paths.host_name()
    hosts = []
    names = list(data.get("hosts", {}))
    if current not in names:
        names.insert(0, current)
    for name in names:
        entry = default_paths.host_entry(name)
        hosts.append({
            "name": name,
            "current": name == current,
            "machine": entry.get("machine", ""),
            "ref_dir": entry.get("ref_dir", ""),
            "nf_work_root": entry.get("nf_work_root", ""),
        })
    overrides = default_paths.env_overrides()
    return {
        "revision": int(data.get("revision") or 0),
        "current": current,
        "machine": default_paths.machine_name(),
        "effective": {"ref_dir": str(default_paths.ref_dir()),
                      "biotools_dir": str(default_paths.biotools_dir()),
                      "nf_work_root": str(default_paths.nf_work_root())},
        "env_overrides": overrides,
        "hosts": hosts,
        "history": list(reversed(data.get("history", [])))[:50],
        "settings_path": str(default_paths.settings_path()),
        "running": _running(),
    }


def _running() -> dict:
    """Which hosts serve now (active_host registry) and whether this one is offline."""
    from .. import config
    from . import active_host
    try:
        status = active_host.status()
    except OSError as exc:
        return {"error": str(exc), "hosts": [], "warnings": [], "offline": config.HOST_OFFLINE}
    return {"mode": status["mode"], "hosts": status["hosts"], "warnings": status["warnings"],
            "version": status["version"], "offline": config.HOST_OFFLINE}


def _validate_path(field: str, value: str) -> str:
    value = (value or "").strip()
    if not value:
        raise SettingsError(f"{LABELS[field]}不可空白")
    if not value.startswith("/") or "\n" in value or len(value) > 512:
        raise SettingsError(f"{LABELS[field]}必須是絕對路徑：{value}")
    return os.path.normpath(value)


def save(hosts: list[dict], *, user: str, revision: int, force: bool = False) -> dict:
    """Replace the host list.  Hosts missing from *hosts* are removed (not the
    current host).  Refused while a job runs if this host's values change."""
    current = default_paths.host_name()
    wanted: dict[str, dict] = {}
    for item in hosts or []:
        name = (item.get("name") or "").strip().lower()
        if not default_paths.HOST_RE.match(name):
            raise SettingsError(f"主機名稱需為英文小寫開頭、最多 32 字（a-z、0-9、-、_）：{name or '（空白）'}")
        if name in wanted:
            raise SettingsError(f"主機名稱重複：{name}")
        wanted[name] = {f: _validate_path(f, item.get(f, "")) for f in default_paths.FIELDS}
        if "machine" in item:
            machine = (item.get("machine") or "").strip().lower()
            if machine and not MACHINE_RE.match(machine):
                raise SettingsError(f"機器名稱格式不正確：{machine}")
            wanted[name]["machine"] = machine
    if current not in wanted:
        raise SettingsError(f"不可移除目前這台主機（{current}）")
    with _locked():
        data = _fresh()
        if int(revision) != data["revision"]:
            raise Conflict("設定已被其他人修改，請重新開啟設定頁")
        old_hosts = data["hosts"]
        mine_old = old_hosts.get(current, {})
        mine_changed = any((mine_old.get(f) or "") != wanted[current][f] for f in default_paths.FIELDS)
        if mine_changed and not force:
            jobs = running_jobs()
            if jobs:
                raise SettingsError("這台主機有工作正在執行，完成後再修改：\n" + "\n".join(jobs[:5]))
        history = []
        for name in sorted(set(old_hosts) | set(wanted)):
            before = old_hosts.get(name, {})
            after = wanted.get(name)
            if after is None:
                history.append({"time": _now(), "user": user, "host": name, "field": "remove",
                                "old": json.dumps({f: before.get(f, "") for f in default_paths.FIELDS},
                                                  ensure_ascii=False), "new": ""})
                continue
            for field in (*default_paths.FIELDS, "machine"):
                if field in after and (before.get(field) or "") != after[field]:
                    history.append({"time": _now(), "user": user, "host": name, "field": field,
                                    "old": before.get(field, ""), "new": after[field]})
        if not history:
            return view()
        data["hosts"] = {name: {**old_hosts.get(name, {}), **values} for name, values in wanted.items()}
        data["revision"] += 1
        data["history"] = (data["history"] + history)[-HISTORY_LIMIT:]
        _write(data)
    return view()


# ---------------------------------------------------------------- checks
def _item(label: str, path: Path, ok: bool, *, required: bool = True, note: str = "") -> dict:
    status = "ok" if ok else ("missing" if required else "warn")
    return {"label": label, "path": str(path), "status": status, "note": note}


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def check(host: str, ref_dir: str, nf_work_root: str) -> dict:
    """Check locations on this machine.  Another host's paths cannot be seen
    from here and are reported as not verified."""
    current = default_paths.host_name()
    if host != current:
        return {"verified": False, "items": [],
                "note": f"這台是 {current}；{host} 的路徑要在 {host} 上檢查（該主機啟動時也會檢查）。"}
    ref = Path(ref_dir)
    bio = ref / default_paths.BIOTOOLS_SUBDIR
    items = [
        _item("平台 reference", ref, ref.is_dir()),
        _item("FASTA（IGV、Somatic）", ref / "Homo_sapiens_assembly38.fasta.fai",
              (ref / "Homo_sapiens_assembly38.fasta.fai").is_file()),
        _item("三級 reference（tertiary/）", ref / "tertiary", (ref / "tertiary").is_dir()),
        _item("ngs_ui 標記", bio / ".ngs_ui_reference", (bio / ".ngs_ui_reference").is_file(),
              required=False, note="同步工具用的標記"),
    ]
    for label, rel, required in RESOURCES:
        items.append(_item(label, bio / rel, (bio / rel).exists(), required=required))
    for name in default_paths.CONTAINER_IMAGES:
        path = bio / default_paths.CONTAINERS_SUBDIR / name
        items.append(_item(f"容器 {name}", path, path.is_file(), required=False,
                           note="" if path.is_file() else "未放入 ngs_ui/containers，暫用舊位置"))
    prs = bio / default_paths.PRS_SUBDIR
    for label, rel in PRS_RESOURCES:
        path = prs / rel
        note = ""
        ok = path.exists()
        if ok and rel.endswith("method2_model_lock.json"):
            ok = _sha256(path) == PRS_LOCK_SHA256
            note = "" if ok else "SHA256 與固定版本不符"
        items.append(_item(label, path, ok, required=False, note=note or ("" if ok else "PRS 無法執行")))
    work = Path(nf_work_root)
    probe = work if work.exists() else work.parent
    writable = probe.is_dir() and os.access(probe, os.W_OK | os.X_OK)
    items.append(_item("Nextflow 工作目錄可寫入", work, writable,
                       note="" if work.exists() else "目錄尚未建立，第一次執行時建立"))
    network = writable and storage.is_network_fs(probe)
    items.append(_item("Nextflow 工作目錄在本機磁碟", work, not network, required=False,
                       note=f"位在網路檔案系統（{storage.filesystem_type(probe)}）" if network else ""))
    return {"verified": True, "items": items,
            "ok": all(i["status"] != "missing" for i in items)}
