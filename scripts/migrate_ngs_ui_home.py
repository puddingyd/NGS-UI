#!/usr/bin/env python3
"""Copy NGS_UI_HOME to the datalake so DGM and DGX can both start NGS-UI.

Plan: docs/ops/DGM_DGX_DUAL_HOST_PLAN.md (stage 1). Standard library only;
run with the system python3 as the service account, on DGM.

  (no option)  CHECK ONLY. Nothing is written. Shows what would be copied,
               the size, free space, running jobs, mount points and files
               that still name the old location.
  --copy       First copy while NGS-UI keeps running (no --delete). Can be
               repeated; each run only copies what changed.
  --final      With ngs-ui.service and every ngs-ui-* timer job stopped and no
               job running: final copy with --delete, then a checksum pass over
               the case/review state and every SQLite database, a size/mtime
               comparison and SQLite quick_check. Writes a marker in the target
               so the copy is never repeated over newer data by accident.
  --verify     Repeat the comparison of --final without copying.

The source is never modified, except that --final checkpoints SQLite
databases left in WAL mode (exactly what closing the service does) so that no
-wal file needs to be copied. systemd is never touched; the commands to
switch the service over are printed at the end.
"""
from __future__ import annotations

import argparse
import datetime
import fnmatch
import json
import os
import re
import shutil
import sqlite3
import subprocess
import sys
import time
from pathlib import Path

DEFAULT_SOURCE = Path("/home/n102968/NGS_UI")
DEFAULT_TARGET = Path("/home/datalake_Intermediate/pipeline/NGS_UI")
COPY_BWLIMIT_MB = 50      # default for --copy while the platform is in use
MARKER = ".ngs_ui_migration.json"

# Not copied (paths relative to the source root). nf_work is a bind mount of
# local NVMe and stays where it is (hosts/<host>.env points at it); the rest is
# local scratch, backups or data no NGS-UI code reads.
EXCLUDES = (
    "/nf_work/",
    "/nf_work.hdd-backup-*/",
    "/.nf_work.ngs-ui-locks/",
    "/prs_validation_work/",
    "/.prs_storage_tool/",
    "/apptainer_tmp/",
    "/tertiary_output_backup/",
    "/nf_stage/",
    "/nf_tmp/",
    "/apptainer_cache/",
    "/NGS-UI/.venv/",
    "/biotools/hg38_gnomad41_genome.txt",
    "/biotools/dbnsfp/",
    "__pycache__/",
    "/" + MARKER,
)
# Present only in the target (shared Python built in stage 0); never deleted.
PROTECT = ("/python3.12/", "/venv/", "/_setup/")
# Stay at their old path on the local disk; hosts/<host>.env points at them.
SQLITE_HEADER = b"SQLite format 3\x00"
KEEP_LOCAL = ("nf_work", ".nf_work.ngs-ui-locks", "prs_validation_work", ".prs_storage_tool")
# Files whose old paths are only a record (what was used when they were
# written); the code opens the configured locations, so they need no edit.
RECORD_FILES = (
    "biotools/genebe/api_pending/*.json",
    "biotools/clinvar_latest/*manifest*.json",
    "biotools/litvar2/*.json",
    "phenotype_data/gene_disease/source_manifest.json",
    "data/unregistered_samples.json",
    "data/jobs/*",
)
# Read-only reference data replaced atomically by its updaters: size and mtime
# are enough. Everything else (case state, reviews, documents) is checksummed.
REFERENCE_DIRS = ("biotools", "phenotype_data", "NGS-UI")
SQLITE_SUFFIXES = (".sqlite", ".sqlite3", ".db")
SQLITE_CHECKSUM_MAX = 8 << 30
QUICK_CHECK_MAX = 2 << 30
JOB_PATTERNS = ("nextflow", "dragen_run", "prs_run", "somatic_run", "pgx_reannotate",
                "hpo_update", "litvar2_update", "postprocess_batch", "build_engine_results")
ACTIVE_STATES = {"queued", "running", "cancelling"}
TEXT_SUFFIXES = {".json", ".env", ".conf", ".cfg", ".ini", ".yml", ".yaml", ".toml", ".txt", ""}


def say(text: str = "") -> None:
    print(text, flush=True)


def human(n: float) -> str:
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if abs(n) < 1024 or unit == "TB":
            return f"{n:.1f} {unit}" if unit != "B" else f"{int(n)} B"
        n /= 1024
    return str(n)


# ── which files take part ───────────────────────────────────────────────────
def excluded(rel: str) -> bool:
    """Whether a path relative to NGS_UI_HOME (no leading slash) is left out."""
    parts = rel.split("/")
    for rule in EXCLUDES:
        pattern = rule.strip("/")
        if not rule.startswith("/"):
            if pattern in parts:
                return True
        elif "/" in pattern:
            if rel == pattern or rel.startswith(pattern + "/"):
                return True
        elif fnmatch.fnmatch(parts[0], pattern):
            return True
    return False


def walk_files(root: Path, *, tops: set[str] | None = None):
    """(path, relative path) of files that are copied, without entering excluded
    or target-only directories, other mounts (like rsync -x) or symlinks."""
    root_dev = root.stat().st_dev
    protected = {p.strip("/") for p in PROTECT}
    for dirpath, dirnames, filenames in os.walk(root):
        base = os.path.relpath(dirpath, root)
        base = "" if base == "." else base
        keep = []
        for name in dirnames:
            rel = f"{base}/{name}" if base else name
            full = os.path.join(dirpath, name)
            if (excluded(rel) or (not base and (name in protected or (tops and name not in tops)))
                    or os.path.islink(full)):
                continue
            try:
                if os.lstat(full).st_dev != root_dev:
                    continue
            except OSError:
                continue
            keep.append(name)
        dirnames[:] = keep
        for name in filenames:
            rel = f"{base}/{name}" if base else name
            if (not base and tops and name not in tops) or excluded(rel):
                continue
            yield Path(dirpath) / name, rel


# ── rsync ──────────────────────────────────────────────────────────────────
def rsync_args(source: Path, target: Path, *, delete: bool = False, dry_run: bool = False,
               itemize: bool = False, stats: bool = False, progress: bool = False,
               bwlimit_mb: int = 0) -> list[str]:
    # -rlptH: no owner/group (same uid on both hosts; avoids chown errors on
    # the NFS export); -x never crosses into another mount such as nf_work.
    args = ["rsync", "-rlptHx"]
    if bwlimit_mb > 0:
        # Unthrottled, rsync fills the page cache with tens of GB waiting to
        # be written to NFS, and every other request on that mount (the web
        # service's reads) queues behind it.  Capping the rate keeps the
        # queue short.  rsync takes KiB/s.
        args.append(f"--bwlimit={bwlimit_mb * 1024}")
    if delete:
        args += ["--delete"] + [f"--filter=P {p}" for p in PROTECT]
    args += [f"--exclude={e}" for e in EXCLUDES]
    if dry_run:
        args.append("--dry-run")
    if itemize:
        args.append("--itemize-changes")
    if stats:
        args.append("--stats")
    if progress:
        args.append("--info=progress2")
    return args + [f"{source}/", f"{target}/"]


def parse_stats(text: str) -> dict:
    out = {}
    for key, pattern in (("files", r"Number of files: ([\d,]+)"),
                         ("regular_files", r"reg: ([\d,]+)"),
                         ("total_size", r"Total file size: ([\d,]+)"),
                         ("transfer_size", r"Total transferred file size: ([\d,]+)")):
        match = re.search(pattern, text)
        if match:
            out[key] = int(match.group(1).replace(",", ""))
    return out


def run(args: list[str], *, capture: bool = False) -> subprocess.CompletedProcess:
    say("+ " + " ".join(args))
    return subprocess.run(args, check=True, text=True,
                          stdout=subprocess.PIPE if capture else None)


def pending_changes(source: Path, target: Path) -> list[str]:
    """Itemized differences (size/mtime/missing/extra) that a copy would fix."""
    out = subprocess.run(rsync_args(source, target, delete=True, dry_run=True, itemize=True),
                         check=True, text=True, stdout=subprocess.PIPE).stdout
    # Timestamp-only lines for directories and symlinks (".d..t", ".L..t") do not matter.
    return [line for line in out.splitlines() if line and not line.startswith((".d", ".L"))]


# ── environment checks ─────────────────────────────────────────────────────
def mount_of(path: Path) -> tuple[str, str]:
    best, fstype = "", ""
    try:
        real = os.path.realpath(path)
        with open("/proc/self/mountinfo", encoding="utf-8") as handle:
            for line in handle:
                left, _, right = line.partition(" - ")
                point = left.split()[4].replace("\\040", " ")
                if (real == point or real.startswith(point.rstrip("/") + "/")) and len(point) >= len(best):
                    best, fstype = point, right.split()[0]
    except (OSError, IndexError):
        pass
    return best, fstype


def service_home() -> tuple[str, str]:
    """(state of ngs-ui.service, NGS_UI_HOME of its running process)."""
    state = subprocess.run(["systemctl", "is-active", "ngs-ui.service"], text=True,
                           capture_output=True, check=False).stdout.strip()
    pid = subprocess.run(["systemctl", "show", "ngs-ui.service", "-p", "MainPID", "--value"],
                         text=True, capture_output=True, check=False).stdout.strip()
    home = ""
    if pid.isdigit() and int(pid) > 0:
        try:
            for entry in Path(f"/proc/{pid}/environ").read_bytes().split(b"\0"):
                if entry.startswith(b"NGS_UI_HOME="):
                    home = entry.split(b"=", 1)[1].decode()
        except OSError:
            home = "?"
    return state, home


def active_units() -> list[str]:
    out = subprocess.run(["systemctl", "list-units", "--state=active,activating", "--no-legend",
                          "--plain", "ngs-ui*.service"], text=True, capture_output=True, check=False).stdout
    return [line.split()[0] for line in out.splitlines() if line.strip()]


def running_jobs() -> list[str]:
    me = str(os.getpid())
    out = subprocess.run(["pgrep", "-af", "|".join(JOB_PATTERNS)], text=True,
                         capture_output=True, check=False).stdout
    return [line for line in out.splitlines() if line.split(" ", 1)[0] != me
            and "migrate_ngs_ui_home" not in line]


def pid_alive(pid) -> bool:
    try:
        os.kill(int(pid), 0)
        return True
    except (ValueError, TypeError, ProcessLookupError):
        return False
    except PermissionError:
        return True


def active_job_states(data_root: Path) -> list[str]:
    found = []
    for state in sorted(data_root.glob("jobs/**/state.json")):
        if len(state.relative_to(data_root).parts) > 5:
            continue
        try:
            value = json.loads(state.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
        status = value.get("status") or value.get("state")
        if status in ACTIVE_STATES:
            alive = pid_alive(value.get("pid")) if value.get("pid") else None
            note = "" if alive else (" (process gone; stale record)" if alive is False else "")
            found.append(f"{state.parent.relative_to(data_root)}: {status}{note}")
    return found


def open_files_under(source: Path) -> list[str]:
    """Files under *source* (outside nf_work) held open by this user's processes."""
    hits, root = [], str(source).rstrip("/") + "/"
    for proc in Path("/proc").iterdir():
        if not proc.name.isdigit() or proc.name == str(os.getpid()):
            continue
        try:
            for fd in (proc / "fd").iterdir():
                target = os.readlink(fd)
                if target.startswith(root) and not excluded(target[len(root):]):
                    cmd = (proc / "comm").read_text().strip()
                    hits.append(f"pid {proc.name} ({cmd}): {target}")
        except OSError:
            continue
    return sorted(set(hits))


def nested_mounts(source: Path) -> list[tuple[str, bool]]:
    """(mount point, excluded?) for mounts inside the source. rsync -x skips them."""
    root = str(source).rstrip("/") + "/"
    out = set()
    try:
        with open("/proc/self/mountinfo", encoding="utf-8") as handle:
            for line in handle:
                point = line.split()[4].replace("\\040", " ")
                if point.startswith(root):
                    out.add((point, excluded(point[len(root):])))
    except OSError:
        pass
    return sorted(out)


def old_path_references(target_or_source: Path, old: Path) -> list[str]:
    """Small config/state files that still contain the old NGS_UI_HOME path."""
    needle = str(old).rstrip("/").encode()
    candidates = []
    base = target_or_source
    for pattern in ("*", "hosts/*", "data/*", "data/*/*.json", "biotools/*/*.json",
                    "biotools/*/*/*.json", "phenotype_data/*.json", "phenotype_data/*/*.json",
                    "OMIM/*.json"):
        candidates.extend(base.glob(pattern))
    hits = []
    for path in sorted(set(candidates)):
        try:
            if (not path.is_file() or path.is_symlink() or path.stat().st_size > (1 << 20)
                    or path.suffix.lower() not in TEXT_SUFFIXES):
                continue
            data = path.read_bytes()
        except OSError:
            continue
        if needle in data:
            lines = [line.strip() for line in data.decode("utf-8", "replace").splitlines()
                     if _moved_reference(line, old)]
            if lines:
                hits.append(f"{path.relative_to(base)}: " + "; ".join(lines[:3])[:240])
    return hits


def is_record(line: str) -> bool:
    rel = line.split(":", 1)[0]
    return any(fnmatch.fnmatch(rel, pattern) for pattern in RECORD_FILES)


def show_references(refs: list[str]) -> None:
    settings = [r for r in refs if not is_record(r)]
    records = [r for r in refs if is_record(r)]
    for line in settings or ["(none)"]:
        say("   " + line)
    if records:
        groups: dict[str, int] = {}
        for line in records:
            folder = os.path.dirname(line.split(":", 1)[0]) or "."
            groups[folder] = groups.get(folder, 0) + 1
        say("   records only (old paths kept as history; the code does not read them): "
            + ", ".join(f"{folder}/ ({n})" for folder, n in sorted(groups.items())))


def _moved_reference(line: str, old: Path) -> bool:
    """A reference to the old home that moves (nf_work and the PRS study stay)."""
    prefix = str(old).rstrip("/")
    for match in re.finditer(re.escape(prefix) + r"(/[^\s\"',;:]*)?", line):
        rest = (match.group(1) or "").lstrip("/")
        # Paths that are not copied (nf_work, NGS-UI/.venv, ...) stay valid
        # at the old location, so pointing at them is intended.
        if rest.split("/")[0] not in KEEP_LOCAL and not excluded(rest):
            return True
    return False


def absolute_symlinks(source: Path) -> list[str]:
    args = ["find", str(source), "-xdev"]
    for exclude in EXCLUDES:
        name = exclude.strip("/")
        if exclude.startswith("/"):
            args += ["(", "-path", str(source / name), "-prune", ")", "-o"]
        else:
            args += ["(", "-name", name, "-prune", ")", "-o"]
    args += ["-type", "l", "-lname", str(source).rstrip("/") + "/*", "-print"]
    out = subprocess.run(args, text=True, capture_output=True, check=False).stdout
    root = str(source).rstrip("/") + "/"
    return [line for line in out.splitlines() if not excluded(line[len(root):])]


def venv_report(target: Path, source: Path) -> list[str]:
    lines = []
    new_python = target / "venv" / "bin" / "python"
    old_python = source / "NGS-UI" / ".venv" / "bin" / "python"
    if not new_python.exists():
        return [f"{new_python} not found (stage 0-4 builds it)"]
    started = time.time()
    try:
        probe = subprocess.run([str(new_python), "-c", "import fastapi, uvicorn, numpy, polars, openpyxl; print('ok')"],
                               text=True, capture_output=True, check=False)
    except OSError as exc:
        return [f"{new_python} cannot run on this host: {exc}"]
    seconds = time.time() - started
    lines.append(f"datalake venv on this host: {'imports OK' if probe.stdout.strip() == 'ok' else 'IMPORT FAILED'}"
                 f" ({seconds:.1f} s){'' if probe.returncode == 0 else ': ' + probe.stderr.strip()[-300:]}")
    if old_python.exists():
        freeze = {}
        for label, python in (("old", old_python), ("new", new_python)):
            try:
                out = subprocess.run([str(python), "-m", "pip", "freeze", "--all"], text=True,
                                     capture_output=True, check=False).stdout
            except OSError:
                out = ""
            freeze[label] = {line.split("==")[0].lower(): line for line in out.splitlines() if "==" in line}
        differ = sorted(name for name in freeze["old"] if freeze["new"].get(name) != freeze["old"][name]
                        and name not in ("pip", "setuptools", "wheel"))
        lines.append("packages differing from the current DGM .venv: " + (", ".join(differ) or "none"))
    return lines


# ── final-pass helpers ─────────────────────────────────────────────────────
def sqlite_files(root: Path, *, max_size: int | None = None) -> list[Path]:
    out = []
    for path, _ in walk_files(root):
        if path.suffix in SQLITE_SUFFIXES and (max_size is None or path.stat().st_size <= max_size):
            out.append(path)
    return sorted(out)


def checkpoint_wal(source: Path) -> list[str]:
    """Fold leftover -wal files back into their databases (no writer is running)."""
    done = []
    for wal in sorted(path for path, _ in walk_files(source) if path.name.endswith("-wal")):
        db = wal.with_name(wal.name[:-4])
        if not db.is_file():
            continue
        conn = sqlite3.connect(db, timeout=60)
        try:
            conn.execute("PRAGMA wal_checkpoint(TRUNCATE)")
        finally:
            conn.close()
        done.append(str(db.relative_to(source)) + ("" if not wal.exists() else " (wal kept, now empty)"))
    return done


def checksum_pass(source: Path, target: Path) -> None:
    """Re-copy by content: all case/review state, and every SQLite database."""
    tops = sorted(p.name for p in source.iterdir()
                  if p.name not in REFERENCE_DIRS and not excluded(p.name))
    args = rsync_args(source, target)[:-2]
    run(args[:1] + ["--checksum", "--info=progress2"] + args[1:]
        + [f"--include=/{name}" + ("/***" if (source / name).is_dir() else "") for name in tops]
        + ["--include=*/"] + [f"--include=*{s}" for s in SQLITE_SUFFIXES]
        + [f"--max-size={SQLITE_CHECKSUM_MAX}", "--exclude=*", "--prune-empty-dirs",
           f"{source}/", f"{target}/"])


def same_mtimes(source: Path, target: Path) -> tuple[int, list[str]]:
    """Copy exact (ns) mtimes for reference data: review/engine/GeneBe caches compare them."""
    fixed, failed = 0, []
    for src, rel in walk_files(source, tops={"biotools", "phenotype_data"}):
        dst = target / rel
        try:
            s, d = src.stat(), dst.stat()
        except OSError:
            continue
        if s.st_size == d.st_size and s.st_mtime_ns != d.st_mtime_ns:
            os.utime(dst, ns=(d.st_atime_ns, s.st_mtime_ns))
            if dst.stat().st_mtime_ns == s.st_mtime_ns:
                fixed += 1
            else:
                failed.append(rel)
    return fixed, failed


def quick_checks(target: Path) -> list[str]:
    problems = []
    for db in sqlite_files(target, max_size=QUICK_CHECK_MAX):
        try:
            with open(db, "rb") as handle:
                if handle.read(16) != SQLITE_HEADER:
                    continue  # e.g. Exomiser's H2 *.mv.db; compared by size/mtime above
        except OSError as exc:
            problems.append(f"{db.relative_to(target)}: {exc}")
            continue
        try:
            # immutable: no locking and no -wal/-shm files left in the copy
            conn = sqlite3.connect(f"file:{db}?immutable=1", uri=True, timeout=30)
            try:
                result = conn.execute("PRAGMA quick_check").fetchone()[0]
            finally:
                conn.close()
        except sqlite3.Error as exc:
            result = str(exc)
        if result != "ok":
            problems.append(f"{db.relative_to(target)}: {result}")
    return problems


def verify(source: Path, target: Path) -> dict:
    say("\n== compare source and target (size/mtime, missing, extra)")
    changes = pending_changes(source, target)
    say(f"   differences: {len(changes)}")
    for line in changes[:20]:
        say("     " + line)
    say("== SQLite quick_check on the copies (databases up to 2 GB)")
    problems = quick_checks(target)
    say("   " + ("all ok" if not problems else "PROBLEMS:"))
    for line in problems:
        say("     " + line)
    return {"differences": changes, "sqlite_problems": problems}


# ── main ───────────────────────────────────────────────────────────────────
def read_marker(target: Path) -> dict:
    try:
        return json.loads((target / MARKER).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


def check(source: Path, target: Path) -> dict:
    say("== locations")
    for label, path in (("source", source), ("target", target)):
        point, fstype = mount_of(path)
        say(f"   {label}: {path}  [{fstype or '?'} at {point or '?'}]")
    state, home = service_home()
    say(f"   ngs-ui.service: {state or 'unknown'}" + (f", NGS_UI_HOME={home}" if home else ""))
    if home and Path(home) == target:
        raise SystemExit("ngs-ui.service already runs from the target; nothing to copy")
    if home and Path(home) != source:
        raise SystemExit(f"ngs-ui.service runs from {home}, not {source}; pass --source")
    marker = read_marker(target)
    if marker.get("final_completed_at"):
        say(f"   target marker: final copy done {marker['final_completed_at']}")

    say("== top level of the source")
    for entry in sorted(source.iterdir()):
        kind = "link" if entry.is_symlink() else "dir" if entry.is_dir() else "file"
        say(f"   {'skip' if excluded(entry.name) else 'copy'}  {entry.name}{'/' if kind == 'dir' else ''}"
            + (f"  -> {os.readlink(entry)}" if kind == "link" else ""))
    say("   also not copied: " + ", ".join(e for e in EXCLUDES if "/" in e.strip("/") or not e.startswith("/")))
    mounts = nested_mounts(source)
    say("== mount points inside the source")
    for point, skip in mounts:
        say(f"   {point}  " + ("(not copied; stays at this path)" if skip else "** NOT EXCLUDED: would be skipped by rsync -x; copy refused **"))
    if not mounts:
        say("   (none)")

    say("== size (rsync dry run; walks the whole tree, may take a few minutes)")
    stats = parse_stats(run(rsync_args(source, target, dry_run=True, stats=True), capture=True).stdout)
    total, transfer = stats.get("total_size", 0), stats.get("transfer_size", 0)
    say(f"   files: {stats.get('files', '?')}, total {human(total)}, still to copy {human(transfer)}")
    probe = target if target.exists() else target.parent
    free = shutil.disk_usage(probe).free
    say(f"   free on target: {human(free)}" + ("" if free > transfer * 1.1 else "  ** NOT ENOUGH **"))

    say("== running now (must be empty before --final)")
    units = active_units()
    jobs = running_jobs()
    states = active_job_states(source / "data")
    say("   active ngs-ui units: " + (", ".join(units) or "none"))
    for line in jobs:
        say("   process: " + line[:200])
    for line in states:
        say("   job record: " + line)
    if not jobs and not states:
        say("   no jobs")

    say("== settings that still name the old location (fix after the copy)")
    refs = old_path_references(source, source)
    show_references(refs)
    links = absolute_symlinks(source)
    say(f"== symlinks pointing into the old location: {len(links)}")
    for line in links[:20]:
        say("   " + line)

    say("== shared Python environment")
    for line in venv_report(target, source):
        say("   " + line)
    return {"stats": stats, "free": free, "units": units, "jobs": jobs, "job_states": states,
            "references": refs, "symlinks": links, "mounts": mounts}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--source", type=Path, default=Path(os.environ.get("NGS_UI_HOME") or DEFAULT_SOURCE))
    ap.add_argument("--target", type=Path, default=DEFAULT_TARGET)
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument("--copy", action="store_true", help="copy while the service runs")
    mode.add_argument("--final", action="store_true", help="final copy; service and jobs stopped")
    mode.add_argument("--verify", action="store_true", help="compare only")
    ap.add_argument("--bwlimit", type=int, default=None, metavar="MB",
                    help="copy rate limit in MB/s (default 50 for --copy so the platform stays usable, "
                         "none for --final; 0 = no limit)")
    args = ap.parse_args()
    source, target = args.source.resolve(), args.target
    if not (source / "NGS-UI").is_dir():
        raise SystemExit(f"{source} does not look like NGS_UI_HOME (no NGS-UI/)")
    if not shutil.which("rsync"):
        raise SystemExit("rsync not found")
    if target.exists() and source == target.resolve():
        raise SystemExit("source and target are the same")
    marker = read_marker(target)
    if (args.copy or args.final) and marker.get("final_completed_at"):
        raise SystemExit(f"the final copy was already made ({marker['final_completed_at']}); the target may "
                         "hold newer data than the source. Not copying again.")

    if args.verify:
        report = verify(source, target)
        return 1 if report["differences"] or report["sqlite_problems"] else 0

    if not (args.copy or args.final):
        check(source, target)
        say("\nCHECK ONLY: nothing was copied. Next: --copy (service may keep running).")
        return 0

    unexpected = [point for point, skip in nested_mounts(source) if not skip]
    if unexpected:
        raise SystemExit("mounts inside the source that rsync -x would silently skip: " + ", ".join(unexpected))

    if args.copy:
        state, home = service_home()
        if home and Path(home) != source:
            raise SystemExit(f"ngs-ui.service runs from {home}, not {source}")
        target.mkdir(parents=True, exist_ok=True)
        started = time.time()
        limit = COPY_BWLIMIT_MB if args.bwlimit is None else args.bwlimit
        say(f"rate limit: {limit} MB/s" if limit > 0 else "rate limit: none")
        run(rsync_args(source, target, progress=True, bwlimit_mb=limit))
        say(f"\nCopy done in {(time.time() - started) / 60:.0f} min. Repeat --copy to catch up, "
            "then stop the service and run --final.")
        return 0

    # --final
    state, _ = service_home()
    units, jobs = active_units(), running_jobs()
    states = [s for s in active_job_states(source / "data") if "stale record" not in s]
    held = open_files_under(source)
    blockers = ([f"ngs-ui.service is {state}"] if state not in ("inactive", "failed", "unknown", "") else []) \
        + [f"unit running: {u}" for u in units] + [f"process: {j[:160]}" for j in jobs] \
        + [f"job record: {s}" for s in states] + [f"open file: {h}" for h in held[:20]]
    if blockers:
        say("Refusing --final while something can still write to the source:")
        for line in blockers:
            say("   " + line)
        return 1
    started = time.time()
    say("== fold SQLite WAL files into their databases")
    for line in checkpoint_wal(source) or ["(none)"]:
        say("   " + line)
    say("== final copy (with --delete; python3.12/, venv/, _setup/ in the target are kept)")
    target.mkdir(parents=True, exist_ok=True)
    run(rsync_args(source, target, delete=True, progress=True, bwlimit_mb=args.bwlimit or 0))
    say("== checksum pass: case/review state and every SQLite database up to 8 GB")
    checksum_pass(source, target)
    say("== exact modification times for reference data")
    fixed, failed = same_mtimes(source, target)
    say(f"   adjusted {fixed}; could not set {len(failed)}" + (": " + ", ".join(failed[:10]) if failed else ""))
    report = verify(source, target)
    refs = old_path_references(target, source)
    say("== settings in the target that still name the old location (fix before starting)")
    show_references(refs)
    ok = not report["differences"] and not report["sqlite_problems"]
    if ok:
        (target / MARKER).write_text(json.dumps({
            "source": str(source), "target": str(target),
            "final_completed_at": datetime.datetime.now().isoformat(timespec="seconds"),
            "minutes": round((time.time() - started) / 60, 1), "mtime_not_settable": failed,
            "old_path_references": [r for r in refs if not is_record(r)],
        }, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    say(f"\nFinal copy {'VERIFIED' if ok else 'HAS DIFFERENCES (see above); service not ready to move'}"
        f" in {(time.time() - started) / 60:.0f} min. The source was not changed and is the rollback.")
    if ok:
        say("Next: fix the files listed above, then follow docs/ops/DGM_DGX_DUAL_HOST_PLAN.md stage 1 "
            "to install the units from the new location and start the service.")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
