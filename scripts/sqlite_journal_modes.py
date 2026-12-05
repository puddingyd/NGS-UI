#!/usr/bin/env python3
"""List the journal mode of every SQLite database under NGS_UI_HOME.

Databases copied from a local disk keep WAL mode in their header.  On the
datalake (NFS) the platform wants the classic DELETE journal, and a writer can
only switch a database out of WAL while no other connection has it open.
A service that keeps a reader open (the WES recurrence table) therefore never
gets switched, and its writer fails with "database is locked".

  python3 scripts/sqlite_journal_modes.py             # list (read-only)
  python3 scripts/sqlite_journal_modes.py --convert   # WAL -> DELETE on NFS

Run --convert only while ngs-ui, ngs-ui-worker and every analysis job are
stopped.  It only changes the journal mode; data are not touched.
"""
from __future__ import annotations

import argparse
import os
import sqlite3
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "backend"))
from app.services import storage  # noqa: E402

HEADER = b"SQLite format 3\x00"
SKIP_DIRS = {"nf_work", ".nf_work.ngs-ui-locks", "prs_validation_work", ".prs_storage_tool",
             "apptainer_tmp", "apptainer_cache", "nf_stage", "nf_tmp", ".venv", "venv",
             "python3.12", "__pycache__", ".git", "dbnsfp", "node_modules"}
SUFFIXES = (".sqlite", ".sqlite3", ".db")


def default_home() -> Path:
    if os.environ.get("NGS_UI_HOME"):
        return Path(os.environ["NGS_UI_HOME"])
    return REPO.parent


def header_mode(path: Path) -> str | None:
    """'WAL', 'DELETE' (rollback journal) or None when not an SQLite file."""
    try:
        with open(path, "rb") as handle:
            head = handle.read(20)
    except OSError:
        return None
    if len(head) < 20 or head[:16] != HEADER:
        return None
    return "WAL" if head[18] == 2 or head[19] == 2 else "DELETE"


def databases(home: Path):
    root_dev = home.stat().st_dev
    for dirpath, dirnames, filenames in os.walk(home):
        keep = []
        for name in dirnames:
            full = Path(dirpath) / name
            if name in SKIP_DIRS or name.startswith("nf_work.hdd-backup") or full.is_symlink():
                continue
            try:
                if full.stat().st_dev != root_dev:
                    continue
            except OSError:
                continue
            keep.append(name)
        dirnames[:] = keep
        for name in filenames:
            if name.endswith(SUFFIXES):
                path = Path(dirpath) / name
                mode = header_mode(path)
                if mode:
                    yield path, mode


def services_running() -> list[str]:
    try:
        out = subprocess.run(["systemctl", "is-active", "ngs-ui", "ngs-ui-worker"],
                             capture_output=True, text=True, check=False).stdout.split()
    except OSError:
        return []
    return [unit for unit, state in zip(("ngs-ui", "ngs-ui-worker"), out) if state == "active"]


def convert(path: Path) -> str:
    conn = sqlite3.connect(str(path), timeout=5)
    try:
        return str(conn.execute("PRAGMA journal_mode=DELETE").fetchone()[0]).upper()
    finally:
        conn.close()


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--home", type=Path, default=default_home())
    ap.add_argument("--convert", action="store_true", help="switch WAL databases on NFS to DELETE")
    ap.add_argument("--force", action="store_true", help="convert even if ngs-ui looks active")
    args = ap.parse_args(argv)
    home = args.home.resolve()
    if args.convert and not args.force:
        running = services_running()
        if running:
            print(f"stop these first: {' '.join(running)} (and make sure no job is running)")
            return 1
    found = sorted(databases(home))
    wal = [(p, storage.is_network_fs(p.parent)) for p, mode in found if mode == "WAL"]
    print(f"{len(found)} SQLite databases under {home}; WAL: {len(wal)}")
    for path, network in wal:
        print(f"   WAL  {path.relative_to(home)}" + ("" if network else "   (local disk: WAL is fine)"))
    if not args.convert:
        if any(n for _, n in wal):
            print("Next (service and jobs stopped): --convert")
        return 0
    failed = 0
    for path, network in wal:
        if not network:
            continue
        try:
            result = convert(path)
        except sqlite3.Error as exc:
            result = f"FAILED ({exc})"
        if result != "DELETE":
            failed += 1
        print(f"   {path.relative_to(home)}: {result}")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
