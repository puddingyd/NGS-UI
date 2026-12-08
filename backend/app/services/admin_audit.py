"""Append-only log of permission-sensitive actions (v10.117).

One JSON object per line in DATA_ROOT/admin_audit.jsonl: account changes
by administrators and the admin-only deletions. Failures to write are
logged but never block the action itself.
"""
from __future__ import annotations

import json
import logging
import os
from datetime import datetime, timezone

from ..config import DATA_ROOT

log = logging.getLogger(__name__)
AUDIT_PATH = DATA_ROOT / "admin_audit.jsonl"


def record(action: str, actor: dict | None, **detail) -> None:
    entry = {
        "at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "action": action,
        "by": (actor or {}).get("username") or "",
        **detail,
    }
    log.info("admin-audit %s", json.dumps(entry, ensure_ascii=False))
    try:
        AUDIT_PATH.parent.mkdir(parents=True, exist_ok=True)
        fd = os.open(AUDIT_PATH, os.O_WRONLY | os.O_CREAT | os.O_APPEND, 0o640)
        with os.fdopen(fd, "a", encoding="utf-8") as fh:
            fh.write(json.dumps(entry, ensure_ascii=False) + "\n")
    except OSError as exc:
        log.warning("admin audit write failed: %s", exc)


def recent(limit: int = 200) -> list[dict]:
    try:
        lines = AUDIT_PATH.read_text(encoding="utf-8").splitlines()
    except OSError:
        return []
    out = []
    for line in reversed(lines[-limit * 2:]):
        try:
            out.append(json.loads(line))
        except ValueError:
            continue
        if len(out) >= limit:
            break
    return out
