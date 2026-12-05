"""Which hosts serve NGS-UI, their heartbeat and code version.

``data/active_host.json`` (shared on the datalake) keeps one entry per host
name (``dgm``, ``dgx`` ...): machine, pid, start time, a heartbeat the web
service refreshes every 30 seconds, the git commit it started with, and the
time it stopped cleanly.

Two modes (``NGS_UI_ACTIVE_HOST_MODE``):

* ``shared`` (default since v10.102): every host serves.  A host is blocked
  only when its host name is already serving on *another machine* (both
  machines configured as, say, ``dgm``), since per-host locks, job slots and
  settings would then be shared by two machines.
* ``exclusive`` (v10.101 behaviour): one host serves at a time.  A host
  claims at startup only when no other host is serving (no entry, released
  on a clean stop, or heartbeat older than two minutes); otherwise it starts
  blocked.  A serving host turns blocked when another host has taken over.

A blocked service answers 503 on every page and API (``main.py``) and writes
nothing shared.  It never claims by itself; restart it.  Heartbeats use the
wall clock of each machine, so their clocks must be in sync (NTP).
"""
from __future__ import annotations

import fcntl
import json
import logging
import os
import socket
import threading
import time
from contextlib import contextmanager
from pathlib import Path

from .. import config

logger = logging.getLogger(__name__)

BEAT_SECONDS = 30
STALE_SECONDS = 120
SCHEMA = 2

_state = {"blocked": False, "claimed": False, "message": "", "active": {}}
_state_lock = threading.Lock()
_beat_thread: threading.Thread | None = None


def enabled() -> bool:
    return (os.environ.get("NGS_UI_ACTIVE_HOST_GUARD") or "1").strip() not in {"0", "false", "no"}


def mode() -> str:
    value = (os.environ.get("NGS_UI_ACTIVE_HOST_MODE") or "shared").strip().lower()
    return "exclusive" if value == "exclusive" else "shared"


def path() -> Path:
    return config.DATA_ROOT / "active_host.json"


@contextmanager
def _locked():
    lock = config.DATA_ROOT / ".active_host.lock"
    lock.parent.mkdir(parents=True, exist_ok=True)
    with lock.open("a+") as handle:
        fcntl.flock(handle.fileno(), fcntl.LOCK_EX)
        try:
            yield
        finally:
            fcntl.flock(handle.fileno(), fcntl.LOCK_UN)


def read() -> dict:
    """{"schema": 2, "hosts": {name: entry}}; the v10.101 single record is converted."""
    try:
        value = json.loads(path().read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {"schema": SCHEMA, "hosts": {}}
    if not isinstance(value, dict):
        return {"schema": SCHEMA, "hosts": {}}
    hosts = value.get("hosts")
    if isinstance(hosts, dict):
        return {"schema": SCHEMA, "hosts": {k: v for k, v in hosts.items() if isinstance(v, dict)}}
    if value.get("host"):                       # v10.101: one record
        entry = {k: v for k, v in value.items() if k != "previous_host"}
        return {"schema": SCHEMA, "hosts": {str(value["host"]): entry}}
    return {"schema": SCHEMA, "hosts": {}}


def _write(data: dict) -> None:
    target = path()
    tmp = target.with_name(f".{target.name}.{socket.gethostname()}.{os.getpid()}.tmp")
    tmp.write_text(json.dumps({"schema": SCHEMA, "hosts": data["hosts"]}, ensure_ascii=False, indent=1),
                   encoding="utf-8")
    os.replace(tmp, target)


def serving(entry: dict, now: float | None = None) -> bool:
    """True while the entry is up (heartbeat fresh, not released)."""
    if not isinstance(entry, dict) or entry.get("released_at"):
        return False
    try:
        beat = float(entry.get("heartbeat") or 0)
    except (TypeError, ValueError):
        return False
    return (now if now is not None else time.time()) - beat < STALE_SECONDS


def _me() -> str:
    return config.HOST_ROLE


def _machine() -> str:
    return socket.gethostname().split(".")[0]


def code_version() -> str:
    """Short git commit of the repo this process runs (empty when unknown)."""
    git = config.REPO_ROOT / ".git"
    try:
        head = (git / "HEAD").read_text(encoding="utf-8").strip()
        if not head.startswith("ref:"):
            return head[:12]
        ref = head.split(None, 1)[1].strip()
        loose = git / ref
        if loose.is_file():
            return loose.read_text(encoding="utf-8").strip()[:12]
        for line in (git / "packed-refs").read_text(encoding="utf-8").splitlines():
            parts = line.split()
            if len(parts) == 2 and parts[1] == ref:
                return parts[0][:12]
    except OSError:
        pass
    return ""


_VERSION = code_version()


def _where(name: str, entry: dict) -> str:
    machine = entry.get("machine") or ""
    return f"{name}（{machine}）" if machine and machine != name else name


def _blocked_message(data: dict, now: float | None = None) -> str:
    mine = data["hosts"].get(_me()) or {}
    if mode() == "shared" or (serving(mine, now) and mine.get("machine") not in ("", None, _machine())):
        return (f"主機名稱 {_me()} 已由機器 {mine.get('machine') or '?'} 使用中；這台（{_machine()}）暫停服務，"
                "避免兩台機器共用同一組主機設定。請確認這台 hosts/*.env 的 NGS_UI_HOST，改好後重新啟動 ngs-ui。")
    others = [(n, e) for n, e in data["hosts"].items() if n != _me() and serving(e, now)]
    where = "、".join(_where(n, e) for n, e in others) or "?"
    first = others[0][0] if others else "?"
    return (f"NGS-UI 目前由 {where} 提供服務；這台（{_me()}）暫停服務，避免兩台同時寫入共用資料。"
            f"要改由這台服務：先停止 {first} 的 ngs-ui，再重新啟動這台的 ngs-ui。")


def _conflict(data: dict, now: float) -> bool:
    mine = data["hosts"].get(_me()) or {}
    if serving(mine, now) and mine.get("machine") not in ("", None, _machine()):
        return True                             # same host name on another machine
    if mode() == "exclusive":
        return any(n != _me() and serving(e, now) for n, e in data["hosts"].items())
    return False


def claim(now: float | None = None) -> dict:
    """Claim at startup; returns {"ok": bool, "data": file content}."""
    now = time.time() if now is None else now
    with _locked():
        data = read()
        if _conflict(data, now):
            return {"ok": False, "data": data}
        data["hosts"][_me()] = {
            "host": _me(), "machine": _machine(), "pid": os.getpid(), "started_at": now,
            "heartbeat": now, "released_at": None, "version": _VERSION, "mode": mode(),
        }
        _write(data)
        return {"ok": True, "data": data}


def beat(now: float | None = None) -> bool:
    """Refresh the heartbeat; False when this host must stop serving."""
    now = time.time() if now is None else now
    with _locked():
        data = read()
        mine = data["hosts"].get(_me())
        if not mine or mine.get("released_at") or mine.get("machine") not in ("", None, _machine()):
            return False
        if mode() == "exclusive" and any(
                n != _me() and serving(e, now) and float(e.get("started_at") or 0) >= float(mine.get("started_at") or 0)
                for n, e in data["hosts"].items()):
            return False                        # another host took over
        mine["heartbeat"] = now
        mine["pid"] = os.getpid()
        _write(data)
        return True


def release(*, host: str | None = None, force: bool = False, now: float | None = None) -> dict:
    """Mark ``host`` (default this host) stopped; another host needs ``force``."""
    now = time.time() if now is None else now
    name = host or _me()
    with _locked():
        data = read()
        entry = data["hosts"].get(name)
        if entry and not entry.get("released_at") and (force or name == _me()):
            if name != _me() or force or entry.get("machine") in ("", None, _machine()):
                entry["released_at"] = now
                _write(data)
        return entry or {}


def _set(**values) -> None:
    with _state_lock:
        _state.update(values)


def blocked() -> bool:
    return bool(_state["blocked"])


def blocked_message() -> str:
    return _state["message"]


def hosts_view(data: dict | None = None, now: float | None = None) -> list[dict]:
    now = time.time() if now is None else now
    data = read() if data is None else data
    rows = []
    for name, entry in sorted(data["hosts"].items()):
        rows.append({
            "host": name, "machine": entry.get("machine") or "", "serving": serving(entry, now),
            "released": bool(entry.get("released_at")), "started_at": entry.get("started_at"),
            "heartbeat": entry.get("heartbeat"), "version": entry.get("version") or "",
            "this_host": name == _me(),
        })
    return rows


def warnings(rows: list[dict]) -> list[str]:
    versions = {r["version"] for r in rows if r["serving"] and r["version"]}
    if len(versions) > 1:
        parts = "、".join(f"{r['host']} {r['version'][:8]}" for r in rows if r["serving"] and r["version"])
        return [f"兩台的程式版本不同（{parts}）：git pull 後每台都要重新啟動 ngs-ui 與 ngs-ui-worker。"]
    return []


def status() -> dict:
    rows = hosts_view()
    return {
        "enabled": enabled(), "mode": mode(), "this_host": _me(), "machine": _machine(),
        "version": _VERSION, "blocked": blocked(), "message": blocked_message(),
        "hosts": rows, "warnings": warnings(rows),
    }


def _beat_loop() -> None:
    while True:
        time.sleep(BEAT_SECONDS)
        if blocked():
            return
        try:
            if not beat():
                data = read()
                _set(blocked=True, claimed=False, message=_blocked_message(data), active=data)
                logger.error("active host: this host (%s) stops serving: %s", _me(), blocked_message())
                return
        except OSError:
            logger.exception("active host heartbeat failed")


def start() -> bool:
    """Startup hook: claim or start blocked.  Returns True when serving."""
    global _beat_thread
    if not enabled():
        return True
    try:
        result = claim()
    except OSError:
        # Shared storage unreadable: serve, as before this guard existed.
        logger.exception("active host claim failed; serving without the guard")
        return True
    if not result["ok"]:
        _set(blocked=True, claimed=False, message=_blocked_message(result["data"]), active=result["data"])
        logger.error("active host: %s", blocked_message())
        return False
    _set(blocked=False, claimed=True, message="", active=result["data"])
    logger.info("active host: this host (%s, mode %s, version %s) is serving", _me(), mode(), _VERSION or "?")
    for warning in warnings(hosts_view(result["data"])):
        logger.warning("active host: %s", warning)
    _beat_thread = threading.Thread(target=_beat_loop, name="active-host-heartbeat", daemon=True)
    _beat_thread.start()
    return True


def stop() -> None:
    """Shutdown hook: release only what this process claimed."""
    if not enabled() or not _state["claimed"] or blocked():
        return
    try:
        release()
    except OSError:
        logger.exception("active host release failed")


ALLOWED_WHEN_BLOCKED = ("/api/healthz", "/api/host")
