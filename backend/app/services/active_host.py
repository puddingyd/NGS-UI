"""Only one host serves NGS-UI at a time (DGM normally, DGX as standby).

``data/active_host.json`` (shared on the datalake) records the host that is
serving and a heartbeat the web service refreshes every 30 seconds.  At
startup a host claims the file when it is free: no record, its own record,
a record the other host released on a clean stop, or a heartbeat older than
two minutes (the other host died).  Otherwise this service starts *blocked*:
every page and API answers 503 with the name of the active host, and nothing
is written to the shared data.  A blocked host never takes over by itself;
restart it once the other host is stopped.  If the record is taken over while
this host is serving, it turns blocked too.

Uses wall-clock time of both hosts, so their clocks must be in sync (NTP).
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

_state = {"blocked": False, "claimed": False, "message": "", "active": {}}
_state_lock = threading.Lock()
_beat_thread: threading.Thread | None = None


def enabled() -> bool:
    return (os.environ.get("NGS_UI_ACTIVE_HOST_GUARD") or "1").strip() not in {"0", "false", "no"}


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
    try:
        value = json.loads(path().read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    return value if isinstance(value, dict) else {}


def _write(record: dict) -> None:
    target = path()
    tmp = target.with_name(f".{target.name}.{socket.gethostname()}.{os.getpid()}.tmp")
    tmp.write_text(json.dumps(record, ensure_ascii=False, indent=1), encoding="utf-8")
    os.replace(tmp, target)


def serving(record: dict, now: float | None = None) -> bool:
    """True while the recorded host is up (heartbeat fresh, not released)."""
    if not record.get("host") or record.get("released_at"):
        return False
    try:
        beat = float(record.get("heartbeat") or 0)
    except (TypeError, ValueError):
        return False
    return (now if now is not None else time.time()) - beat < STALE_SECONDS


def _me() -> str:
    return config.HOST_ROLE


def _blocked_message(record: dict) -> str:
    host = record.get("host") or "?"
    machine = record.get("machine") or ""
    where = f"{host}（{machine}）" if machine and machine != host else host
    return (f"NGS-UI 目前由 {where} 提供服務；這台（{_me()}）暫停服務，避免兩台同時寫入共用資料。"
            f"要改由這台服務：先停止 {host} 的 ngs-ui，再重新啟動這台的 ngs-ui。")


def claim(now: float | None = None) -> dict:
    """Claim at startup; returns {"ok": bool, "active": record}."""
    now = time.time() if now is None else now
    with _locked():
        record = read()
        if record.get("host") not in ("", None, _me()) and serving(record, now):
            return {"ok": False, "active": record}
        previous = record.get("host") or ""
        mine = {
            "host": _me(), "machine": socket.gethostname().split(".")[0], "pid": os.getpid(),
            "started_at": now, "heartbeat": now, "released_at": None,
            "previous_host": previous if previous != _me() else record.get("previous_host", ""),
        }
        _write(mine)
        return {"ok": True, "active": mine}


def beat(now: float | None = None) -> bool:
    """Refresh the heartbeat; False when another host has taken over."""
    now = time.time() if now is None else now
    with _locked():
        record = read()
        if record.get("host") != _me() or record.get("released_at"):
            return False
        record["heartbeat"] = now
        record["pid"] = os.getpid()
        _write(record)
        return True


def release(*, force: bool = False, now: float | None = None) -> dict:
    """Mark the record released (clean stop), or any record with ``force``."""
    now = time.time() if now is None else now
    with _locked():
        record = read()
        if record.get("host") and (force or record.get("host") == _me()) and not record.get("released_at"):
            record["released_at"] = now
            _write(record)
        return record


def _set(**values) -> None:
    with _state_lock:
        _state.update(values)


def blocked() -> bool:
    return bool(_state["blocked"])


def blocked_message() -> str:
    return _state["message"]


def status() -> dict:
    record = read()
    return {
        "enabled": enabled(), "this_host": _me(), "blocked": blocked(), "message": blocked_message(),
        "active": record, "active_serving": serving(record),
    }


def _beat_loop() -> None:
    while True:
        time.sleep(BEAT_SECONDS)
        if blocked():
            return
        try:
            if not beat():
                record = read()
                _set(blocked=True, claimed=False, message=_blocked_message(record), active=record)
                logger.error("active host: %s took over; this host stops serving", record.get("host"))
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
        _set(blocked=True, claimed=False, message=_blocked_message(result["active"]), active=result["active"])
        logger.error("active host: %s", blocked_message())
        return False
    _set(blocked=False, claimed=True, message="", active=result["active"])
    logger.info("active host: this host (%s) is serving", _me())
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
