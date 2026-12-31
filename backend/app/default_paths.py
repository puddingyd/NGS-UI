"""Host-specific locations: platform reference and Nextflow work root.

Standard library only: imported by the service, by the worker processes and by
standalone scripts (which must not import ``app.config``).  Also runnable as a
script so shell scripts can ask for a value::

    python3 backend/app/default_paths.py biotools_dir

Each host (DGM, DGX, B200, ...) has two settings, kept in the shared file
``DATA_ROOT/host_settings.json`` and edited on the settings page:

    ref_dir       platform reference: the pipeline reference (FASTA, tertiary/)
                  with the platform's databases, tools, containers and PRS
                  resources below ``ref_dir/ngs_ui`` (former NGS_UI_HOME/biotools)
    nf_work_root  local Nextflow work/cache root (tertiary and PRS)

Every lookup reads the file again when it changed, so a change applies without
restarting the service.  An environment variable of the same name
(``NGS_UI_REF_DIR``, ``NGS_UI_BIOTOOLS_DIR``, ``NGS_UI_TERTIARY_NF_WORK_ROOT``)
overrides the file; job workers get the values in force when the job started
(``job_env()``), so one job never mixes two locations.

Which host this is: ``NGS_UI_HOST``; without it (a script started by hand) the
host whose recorded machine name equals this machine's hostname; else ``dgm``.
"""
from __future__ import annotations

import json
import os
import re
import socket
import sys
import threading
import time
from pathlib import Path

DEFAULT_REF_DIR = "/home/pipeline/reference/hg38"
BIOTOOLS_SUBDIR = "ngs_ui"
CONTAINERS_SUBDIR = "containers"
PRS_SUBDIR = "prs/intervene"
DEFAULT_HOST = "dgm"
SETTINGS_NAME = "host_settings.json"
SETTINGS_SCHEMA = 1
FIELDS = ("ref_dir", "nf_work_root")
HOST_RE = re.compile(r"^[a-z][a-z0-9_-]{0,31}$")
# Where the shared pipeline containers used to be found (transition fallback).
CONTAINER_FALLBACK_DIRS = (
    "/datalake_Intermediate/pipeline/nextflow_containers",
    "/home/datalake_Intermediate/pipeline/nextflow_containers",
    "/home/pipeline/nextflow_containers",
)
# Images NGS-UI itself runs (Somatic, AutoMap, AnnotSV, PharmCAT, bcftools, HLA),
# copied into ref_dir/ngs_ui/containers by `ngs_ui_reference.py import-containers`.
CONTAINER_IMAGES = ("annotsv_3.5.10.sif", "automap_1.3.sif", "bcftools_1.23.1.sif",
                    "gatk_4.6.2.0.sif", "optitype_1.3.5.sif", "pharmcat_3.2.0.sif",
                    "samtools_1.23.1.sif", "t1k_1.0.10.sif", "vep_115.sif")
ENV_FOR_FIELD = {"ref_dir": "NGS_UI_REF_DIR", "nf_work_root": "NGS_UI_TERTIARY_NF_WORK_ROOT"}

_REPO = Path(__file__).resolve().parents[2]
_CACHE_SECONDS = 0.5
_lock = threading.Lock()
_cache: dict = {"path": None, "checked": 0.0, "stamp": None, "data": None}


def _env_path(name: str) -> Path | None:
    value = (os.environ.get(name) or "").strip()
    return Path(value) if value else None


# ---------------------------------------------------------------- locations
def ngs_ui_home() -> Path:
    if os.environ.get("NGS_UI_HOME"):
        return Path(os.environ["NGS_UI_HOME"])
    if _REPO.name == "NGS-UI" and _REPO.parent.name == "NGS_UI":
        return _REPO.parent
    return _REPO


def data_root() -> Path:
    return _env_path("NGS_UI_DATA_ROOT") or ngs_ui_home() / "data"


def settings_path() -> Path:
    return _env_path("NGS_UI_HOST_SETTINGS") or data_root() / SETTINGS_NAME


# ---------------------------------------------------------------- settings file
def _stamp(path: Path):
    try:
        st = path.stat()
    except OSError:
        return None
    return (st.st_ino, st.st_size, st.st_mtime_ns)


def load_settings(*, fresh: bool = False) -> dict:
    """The settings file (empty structure when missing or unreadable)."""
    path = settings_path()
    now = time.monotonic()
    with _lock:
        if (not fresh and _cache["path"] == path and _cache["data"] is not None
                and now - _cache["checked"] < _CACHE_SECONDS):
            return _cache["data"]
        stamp = _stamp(path)
        if _cache["path"] == path and _cache["stamp"] == stamp and _cache["data"] is not None:
            _cache["checked"] = now
            return _cache["data"]
        data = {"schema": SETTINGS_SCHEMA, "revision": 0, "hosts": {}, "history": []}
        if stamp is not None:
            try:
                loaded = json.loads(path.read_text(encoding="utf-8"))
                if isinstance(loaded, dict) and isinstance(loaded.get("hosts"), dict):
                    data.update(loaded)
            except (OSError, ValueError):
                pass
        _cache.update(path=path, checked=now, stamp=stamp, data=data)
        return data


def clear_cache() -> None:
    with _lock:
        _cache.update(path=None, checked=0.0, stamp=None, data=None)


def machine_name() -> str:
    return socket.gethostname().split(".")[0].lower()


def host_name() -> str:
    """This host's name (``NGS_UI_HOST``, else matched by machine name)."""
    explicit = (os.environ.get("NGS_UI_HOST") or "").strip().lower()
    if explicit:
        return explicit
    machine = machine_name()
    for name, entry in load_settings().get("hosts", {}).items():
        if isinstance(entry, dict) and (entry.get("machine") or "").lower() == machine:
            return name
    return DEFAULT_HOST


def host_entry(host: str | None = None) -> dict:
    entry = load_settings().get("hosts", {}).get(host or host_name())
    return entry if isinstance(entry, dict) else {}


def _setting(field: str, host: str | None = None) -> Path | None:
    value = (host_entry(host).get(field) or "").strip()
    return Path(value) if value else None


# ---------------------------------------------------------------- resolved paths
def ref_dir(host: str | None = None) -> Path:
    """Platform reference directory of this (or the named) host."""
    if host is None:
        env = _env_path("NGS_UI_REF_DIR")
        if env:
            return env
    return _setting("ref_dir", host) or Path(DEFAULT_REF_DIR)


def biotools_dir(host: str | None = None) -> Path:
    """Platform databases and tools: ``ref_dir/ngs_ui``."""
    if host is None:
        env = _env_path("NGS_UI_BIOTOOLS_DIR")
        if env:
            return env
    return ref_dir(host) / BIOTOOLS_SUBDIR


def nf_work_root(host: str | None = None) -> Path:
    """Local Nextflow work root of this (or the named) host."""
    if host is None:
        env = _env_path("NGS_UI_TERTIARY_NF_WORK_ROOT")
        if env:
            return env
    return _setting("nf_work_root", host) or ngs_ui_home() / "nf_work"


def containers_dir(host: str | None = None) -> Path:
    return biotools_dir(host) / CONTAINERS_SUBDIR


def prs_dir(host: str | None = None) -> Path:
    """INTERVENE PRS resources (scoring files, panels, model, containers)."""
    return biotools_dir(host) / PRS_SUBDIR


def container(name: str) -> Path:
    """A container image: ``ngs_ui/containers/<name>``, else a shared pipeline
    container directory (transition), else the ``ngs_ui`` path."""
    primary = containers_dir() / name
    if primary.is_file():
        return primary
    for base in CONTAINER_FALLBACK_DIRS:
        candidate = Path(base) / name
        if candidate.is_file():
            return candidate
    return primary


def annotsv_annotations_dir() -> Path:
    """AnnotSV annotations shared with the tertiary pipeline."""
    return ref_dir() / "tertiary" / "annotsv_annotations" / "share" / "AnnotSV"


def env_overrides() -> dict[str, str]:
    """Environment variables overriding this host's settings."""
    names = ("NGS_UI_REF_DIR", "NGS_UI_BIOTOOLS_DIR", "NGS_UI_TERTIARY_NF_WORK_ROOT")
    return {name: os.environ[name] for name in names if (os.environ.get(name) or "").strip()}


def job_env(env: dict | None = None) -> dict:
    """*env* (default: this process's) with the locations in force now, for a
    job worker: the whole job then uses one set even if the settings change."""
    out = dict(os.environ if env is None else env)
    out["NGS_UI_HOST"] = host_name()
    out["NGS_UI_REF_DIR"] = str(ref_dir())
    out["NGS_UI_BIOTOOLS_DIR"] = str(biotools_dir())
    out["NGS_UI_TERTIARY_NF_WORK_ROOT"] = str(nf_work_root())
    return out


def snapshot() -> dict:
    """The locations in force now (recorded in job state)."""
    return snapshot_of(job_env({}))


def snapshot_of(env: dict) -> dict:
    """The locations recorded in a ``job_env()`` result."""
    return {"host": env.get("NGS_UI_HOST", ""), "ref_dir": env.get("NGS_UI_REF_DIR", ""),
            "biotools_dir": env.get("NGS_UI_BIOTOOLS_DIR", ""),
            "nf_work_root": env.get("NGS_UI_TERTIARY_NF_WORK_ROOT", "")}


# ---------------------------------------------------------------- placeholders
_PLACEHOLDER = re.compile(r"\$\{(ref_dir|biotools_dir|prs_dir|containers_dir|nf_work_root|binds)\}")


def expand(value):
    """Replace ``${ref_dir}``, ``${biotools_dir}``, ``${prs_dir}``,
    ``${containers_dir}`` and ``${nf_work_root}`` in strings (recursively in
    lists and dicts) with this host's paths; ``${binds}`` becomes the
    comma-separated ``container_binds()`` (for ``apptainer --bind``)."""
    if isinstance(value, str):
        if "${" not in value:
            return value
        table = {"ref_dir": ref_dir, "biotools_dir": biotools_dir, "prs_dir": prs_dir,
                 "containers_dir": containers_dir, "nf_work_root": nf_work_root,
                 "binds": lambda: ",".join(container_binds())}
        out = _PLACEHOLDER.sub(lambda m: str(table[m.group(1)]()), value)
        if "${binds}" in value:  # no directory to add: no empty bind entry
            out = re.sub(r",{2,}", ",", out).strip(",")
        return out
    if isinstance(value, list):
        return [expand(v) for v in value]
    if isinstance(value, dict):
        return {k: expand(v) for k, v in value.items()}
    return value


# Nextflow/Groovy configs use ${...} themselves: files moved into the platform
# reference carry @NGS_UI_*@ tokens instead, replaced when a job renders them.
TOKENS = {"@NGS_UI_PRS_DIR@": prs_dir, "@NGS_UI_REF_DIR@": ref_dir,
          "@NGS_UI_BIOTOOLS_DIR@": biotools_dir}
DATALAKE_MOUNTS = ("/datalake_Intermediate", "/datalake_Raw",
                   "/home/datalake_Intermediate", "/home/datalake_Raw")


def expand_tokens(text: str) -> str:
    for token, value in TOKENS.items():
        if token in text:
            text = text.replace(token, str(value()))
    return text


def container_binds() -> list[str]:
    """Host directories containers must see: the platform reference (and where
    its symlinks lead), the Nextflow work root and the datalake mounts.
    Existing directories only; a directory inside another listed one is
    left out."""
    found: list[Path] = []
    for path in (ref_dir(), biotools_dir(), prs_dir(), nf_work_root(), *map(Path, DATALAKE_MOUNTS)):
        for candidate in (path, path.resolve()):
            if candidate.is_dir() and candidate not in found:
                found.append(candidate)
    found.sort(key=lambda p: len(p.parts))
    kept: list[Path] = []
    for path in found:
        if not any(path == k or k in path.parents for k in kept):
            kept.append(path)
    return [str(p) for p in kept]


def main(argv: list[str]) -> int:
    names = {"ref_dir": ref_dir, "biotools_dir": biotools_dir, "nf_work_root": nf_work_root,
             "containers_dir": containers_dir, "prs_dir": prs_dir, "host": host_name,
             "settings_path": settings_path}
    if len(argv) != 2 or argv[1] not in names:
        print("usage: default_paths.py " + "|".join(names), file=sys.stderr)
        return 2
    print(names[argv[1]]())
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
