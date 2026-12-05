"""Which host this NGS-UI process runs on, and storage sanity checks.

Used by GET /api/host (frontend path text) and logged once at startup.
"""
from __future__ import annotations

from pathlib import Path

from .. import config
from . import storage


def _place(path: Path) -> dict:
    fstype = storage.filesystem_type(path)
    return {
        "path": str(path),
        "fstype": fstype or "",
        "network": storage.is_network_fs(path),
    }


def warnings() -> list[str]:
    out: list[str] = []
    if not config.HOST_ROLE_EXPLICIT:
        out.append("NGS_UI_HOST 未設定，暫以 dgm 執行；請在主機設定檔（deploy/hosts/*.env）指定 dgm 或 dgx。")
    for label, path, env in (
        ("三級 Nextflow 暫存", config.TERTIARY_NF_WORK_ROOT, "NGS_UI_TERTIARY_NF_WORK_ROOT"),
        ("PRS 工作區", config.PRS_WORK_ROOT, "NGS_UI_PRS_WORK_ROOT"),
    ):
        if storage.is_network_fs(path):
            out.append(f"{label}（{path}）位在網路檔案系統，請以 {env} 指到本機磁碟。")
    return out


def summary() -> dict:
    legacy = []
    for kind, root in (
        ("pipeline", config.LEGACY_PIPELINE_OUT_ROOT),
        ("ui", config.LEGACY_TERTIARY_OUTPUT_ROOT),
    ):
        if root.is_dir():
            legacy.append({"kind": kind, "path": str(root)})
    return {
        "host": config.HOST_ROLE,
        "explicit": config.HOST_ROLE_EXPLICIT,
        "tertiary_root": str(config.PIPELINE_OUT_ROOT),
        "legacy_roots": legacy,
        "storage": {
            "ngs_ui_home": _place(config.NGS_UI_HOME),
            "data_root": _place(config.DATA_ROOT),
            "nf_work_root": _place(config.TERTIARY_NF_WORK_ROOT),
            "sqlite_journal": storage.sqlite_journal_mode(config.MANUAL_ACMG_DB),
        },
        "warnings": warnings(),
        "active_host": _active_host(),
    }


def _active_host() -> dict:
    from . import active_host
    try:
        return active_host.status()
    except OSError as exc:
        return {"error": str(exc)}
