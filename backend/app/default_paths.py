"""Default locations of the host-local reference tree (standard library only).

Every host (DGM, DGX, B200) keeps the pipeline reference and the platform's
reference databases/tools on its own disk under the same path:

    /home/pipeline/reference/hg38/          NGS_UI_REF_DIR      (pipeline reference)
    /home/pipeline/reference/hg38/ngs_ui/   NGS_UI_BIOTOOLS_DIR (former NGS_UI_HOME/biotools)

Scripts that must not import ``app.config`` (it has side effects) use these
helpers so they resolve the same defaults as the service.
"""
from __future__ import annotations

import os
from pathlib import Path

DEFAULT_REF_DIR = "/home/pipeline/reference/hg38"
BIOTOOLS_SUBDIR = "ngs_ui"


def _env_path(name: str) -> Path | None:
    value = (os.environ.get(name) or "").strip()
    return Path(value) if value else None


def ref_dir() -> Path:
    """Host-local pipeline reference directory (``NGS_UI_REF_DIR``)."""
    return _env_path("NGS_UI_REF_DIR") or Path(DEFAULT_REF_DIR)


def biotools_dir() -> Path:
    """Platform reference databases and tools (``NGS_UI_BIOTOOLS_DIR``)."""
    return _env_path("NGS_UI_BIOTOOLS_DIR") or ref_dir() / BIOTOOLS_SUBDIR


def annotsv_annotations_dir() -> Path:
    """AnnotSV annotations shared with the tertiary pipeline."""
    return ref_dir() / "tertiary" / "annotsv_annotations" / "share" / "AnnotSV"
