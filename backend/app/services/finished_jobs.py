"""Skip finished background jobs when looking for the ones still running.

The "is this sample being analysed?" check runs every time a case is picked in
「載入新個案」 and when the list opens. It used to read every job folder ever
created (hundreds of tertiary jobs); on the shared network drive each open is a
round trip, so the check took about 2 seconds.

A finished job never becomes active again: every submission gets a new job ID
(timestamp + random, or a random UUID). So once a job's state is final and its
state file has not changed for SETTLE_SECONDS, this process remembers it and
stops reading it. The settle window covers a worker that writes its first
"running" state a moment after something else marked the job failed.
"""
from __future__ import annotations

import os
import threading
import time
from pathlib import Path
from typing import Callable, Iterator

SETTLE_SECONDS = 600

_lock = threading.Lock()
_finished: dict[str, set[str]] = {}


def _settled(state_file: Path) -> bool:
    try:
        return time.time() - state_file.stat().st_mtime >= SETTLE_SECONDS
    except OSError:
        return False


def scan(root: Path, read: Callable[[str], dict | None],
         finished: Callable[[dict], bool]) -> Iterator[tuple[str, dict]]:
    """Yield (job folder name, state) for jobs under `root` that may be active.

    `read(name)` returns the job state (None to skip the folder);
    `finished(state)` says whether that state is final.
    """
    root = Path(root)
    with _lock:
        known = set(_finished.get(str(root), ()))
    try:
        entries = list(os.scandir(root))
    except OSError:
        return
    for entry in entries:
        name = entry.name
        if name in known or name.startswith((".", "_")):
            continue
        try:
            if not entry.is_dir():
                continue
        except OSError:
            continue
        state = read(name)
        if state is None:
            continue
        if finished(state):
            if _settled(Path(entry.path) / "state.json"):
                with _lock:
                    _finished.setdefault(str(root), set()).add(name)
            continue
        yield name, state


def forget() -> None:
    """Drop what was remembered (tests)."""
    with _lock:
        _finished.clear()
