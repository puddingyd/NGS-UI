"""Map datalake paths between the old and the shared mount locations.

Every host mounts the datalake at the root (plan docs/ops/DGM_DGX_DUAL_HOST_PLAN.md
section 0.6):

    /datalake_Intermediate          (DGM previously: /home/datalake_Intermediate)
    /datalake_Raw/datalake_Raw      (DGM previously: /home/datalake_Raw)

Case records written before the change (pipeline_source.json, sample metadata,
job state, indexes) keep the old ``/home/datalake_*`` paths.  ``localize()``
turns a stored path into one that exists on this host: while both locations
are mounted (DGM during the transition) a path is returned unchanged; on a
host with only one of them (B200: only ``/datalake_*``) it is rewritten.
Matching is by whole path components.  Standard library only.
"""
from __future__ import annotations

import os
from functools import lru_cache
from pathlib import Path

# (old prefix, shared prefix)
PREFIXES = (
    ("/home/datalake_Intermediate", "/datalake_Intermediate"),
    ("/home/datalake_Raw", "/datalake_Raw/datalake_Raw"),
)


@lru_cache(maxsize=None)
def _mounted(prefix: str) -> bool:
    """The directory exists and is not empty (an empty mount point whose
    mount failed does not count).  Cached for the life of the process."""
    try:
        with os.scandir(prefix) as entries:
            return any(True for _ in entries)
    except OSError:
        return False


def _swap(text: str, old: str, new: str) -> str | None:
    if text == old or text.startswith(old + "/"):
        return new + text[len(old):]
    return None


def canonical(path) -> str:
    """The shared-mount spelling of *path* (string in, string out)."""
    text = os.fspath(path) if path is not None else ""
    for old, new in PREFIXES:
        swapped = _swap(text, old, new)
        if swapped is not None:
            return swapped
    return text


def localize(path):
    """*path* rewritten to the datalake location mounted on this host.

    Returns the same type it was given (``str`` or ``Path``); empty values and
    paths outside the datalake are returned unchanged.
    """
    if not path:
        return path
    text = os.fspath(path)
    for old, new in PREFIXES:
        for src, dst in ((old, new), (new, old)):
            swapped = _swap(text, src, dst)
            if swapped is not None and not _mounted(src) and _mounted(dst):
                return Path(swapped) if isinstance(path, Path) else swapped
    return path


def host_default(spec: str) -> str:
    """Default for a path setting written with the shared spelling.

    *spec* is one path or a ``:``-separated list.  Each entry becomes the
    shared ``/datalake_*`` form when that mount exists here, otherwise the old
    ``/home/datalake_*`` form when that one exists (a host not yet moved), so
    deploying the code before adding the mounts changes nothing.
    """
    return ":".join(os.fspath(localize(canonical(part))) if part else part
                    for part in spec.split(":"))


def clear_cache() -> None:
    _mounted.cache_clear()
