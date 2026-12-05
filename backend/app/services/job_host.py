"""Which host runs a background job.

Only one host serves NGS-UI at a time (DGM normally, DGX as standby), but a
detached worker keeps running after its web service stops.  A job records
the host that started it; another host must not judge it by PID (the PID
means nothing there) or signal it.  Jobs written before this field existed
have no host and are treated as local, as before.
"""
from __future__ import annotations

from .. import config


class ForeignJobError(RuntimeError):
    """The job runs on another host; act on it there."""


def current() -> str:
    return config.HOST_ROLE


def stamp(state: dict) -> dict:
    state["host"] = current()
    return state


def host_of(state) -> str:
    if isinstance(state, dict):
        value = state.get("host")
        if isinstance(value, str) and value:
            return value
    return ""


def foreign(state) -> bool:
    host = host_of(state)
    return bool(host) and host != current()


def message(state) -> str:
    host = host_of(state)
    return f"這個工作在 {host} 上執行；請到 {host} 的網頁操作"


def offline_message(what: str) -> str:
    return f"這台主機（{current()}）沒有對外網路，無法{what}；請到有網路的主機（DGM）的網頁操作。"


def require_local(state) -> None:
    if foreign(state):
        raise ForeignJobError(message(state))
