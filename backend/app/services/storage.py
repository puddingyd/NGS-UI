"""Storage helpers for files that may live on a shared network filesystem.

The platform state (data/, patient_documents/, biotools/...) is moving to the
datalake NFS export so that DGM and DGX can both start NGS-UI.  SQLite's WAL
journal keeps its index in a shared-memory file and is not safe on a network
filesystem, so databases that live there use the classic rollback journal
(DELETE).  Databases on a local disk keep WAL exactly as before.

NGS_UI_SQLITE_JOURNAL_MODE overrides the automatic choice:
  auto (default) - DELETE on a network filesystem, WAL otherwise
  wal / delete   - force one mode everywhere
"""
from __future__ import annotations

import functools
import logging
import os
import sqlite3
from pathlib import Path

log = logging.getLogger(__name__)

NETWORK_FILESYSTEMS = frozenset({
    "nfs", "nfs4", "cifs", "smb3", "smbfs", "9p", "afs", "ceph", "glusterfs",
    "lustre", "gpfs", "beegfs", "fuse.sshfs", "fuse.glusterfs", "fuse.cephfs",
})
MOUNTINFO = "/proc/self/mountinfo"


def _unescape(field: str) -> str:
    # mountinfo escapes space, tab, newline and backslash as \ooo.
    out, i = [], 0
    while i < len(field):
        if field[i] == "\\" and i + 3 < len(field) and field[i + 1:i + 4].isdigit():
            out.append(chr(int(field[i + 1:i + 4], 8)))
            i += 4
        else:
            out.append(field[i])
            i += 1
    return "".join(out)


def read_mounts(mountinfo: str = MOUNTINFO) -> list[tuple[str, str]]:
    """Return (mount point, filesystem type) for every mount, in file order."""
    mounts = []
    try:
        with open(mountinfo, encoding="utf-8", errors="replace") as handle:
            for line in handle:
                left, sep, right = line.partition(" - ")
                fields = left.split()
                if not sep or len(fields) < 5 or not right.split():
                    continue
                mounts.append((_unescape(fields[4]), right.split()[0]))
    except OSError:
        return []
    return mounts


def _existing(path: Path) -> Path:
    path = Path(os.path.abspath(path))
    while not path.exists() and path != path.parent:
        path = path.parent
    return path


@functools.lru_cache(maxsize=128)
def _fs_type_cached(resolved: str, mountinfo: str) -> str | None:
    best, best_type = "", None
    for point, fstype in read_mounts(mountinfo):
        prefix = point.rstrip("/") + "/"
        if (resolved == point or resolved.startswith(prefix) or point == "/") and len(point) >= len(best):
            # Later entries with the same mount point win: they are mounted on top.
            best, best_type = point, fstype
    return best_type


def filesystem_type(path: str | os.PathLike, mountinfo: str = MOUNTINFO) -> str | None:
    """Filesystem type of the mount holding *path* (nearest existing parent)."""
    resolved = os.path.realpath(_existing(Path(path)))
    return _fs_type_cached(resolved, mountinfo)


def is_network_fs(path: str | os.PathLike, mountinfo: str = MOUNTINFO) -> bool:
    fstype = filesystem_type(path, mountinfo) or ""
    return fstype in NETWORK_FILESYSTEMS or fstype.startswith("nfs")


def sqlite_journal_mode(db_path: str | os.PathLike, mountinfo: str = MOUNTINFO) -> str:
    """'WAL' or 'DELETE' for a database at *db_path*."""
    forced = (os.environ.get("NGS_UI_SQLITE_JOURNAL_MODE") or "auto").strip().lower()
    if forced == "wal":
        return "WAL"
    if forced == "delete":
        return "DELETE"
    if forced != "auto":
        log.warning("ignoring NGS_UI_SQLITE_JOURNAL_MODE=%r (use auto, wal or delete)", forced)
    return "DELETE" if is_network_fs(Path(db_path).parent, mountinfo) else "WAL"


def apply_sqlite_journal_mode(conn: sqlite3.Connection, db_path: str | os.PathLike) -> str:
    """Set the journal mode for *conn* and return the mode SQLite reports.

    Switching an existing WAL database to DELETE only succeeds when no other
    connection has it open; otherwise SQLite keeps WAL and the next connection
    tries again.
    """
    wanted = sqlite_journal_mode(db_path)
    try:
        row = conn.execute(f"PRAGMA journal_mode={wanted}").fetchone()
    except sqlite3.OperationalError as exc:
        # Leaving WAL needs every other connection closed; a reader elsewhere
        # (the web service) makes SQLite answer "database is locked".  Keep
        # working in the current mode instead of failing the caller;
        # scripts/sqlite_journal_modes.py --convert fixes it while stopped.
        log.warning("sqlite %s: cannot switch to journal_mode=%s now (%s)", db_path, wanted, exc)
        row = conn.execute("PRAGMA journal_mode").fetchone()
    actual = str(row[0]).upper() if row else wanted
    if actual != wanted:
        log.warning("sqlite %s: wanted journal_mode=%s, still %s", db_path, wanted, actual)
    return actual


def without_paths(value):
    """*value* with every ``"path"`` key removed, recursively.

    File signatures record path, size and mtime.  Comparing them without the
    path lets a copy that keeps size and mtime (rsync -a to the datalake, or
    the same file seen through another mount) count as unchanged, so moving
    NGS_UI_HOME does not rebuild every case.
    """
    if isinstance(value, dict):
        return {key: without_paths(item) for key, item in value.items() if key != "path"}
    if isinstance(value, list):
        return [without_paths(item) for item in value]
    return value
