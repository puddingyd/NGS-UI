"""Pipeline worker — spawned by dragen_jobs.start_job().

Runs the tertiary chain end-to-end on either a DRAGEN hard-filtered
VCF (`--mode dragen`) or an in-house ensemble Nextflow output
(`--mode inhouse`). Steps:

    1. acquire per-sample locks
    2. write a v3.x samplesheet       → data/jobs/tertiary/<job>/samplesheet.csv
    3. always run Nextflow -resume    → job-private staging/<source SID>/
    4. validate staged 00-07 outputs  (SNV, mito, STR, CNV/SV AnnotSV, PGx)
    5. prepare staged post-processing → audit + optional ploidy/MITOMAP output
    6. post-processing                → disposable SNV working TSV → sparse
                                          overlay + review TSV + gene index
                                          (GeneBe writes a SECOND opinion to
                                           GENEBE_* columns)
    7. transactionally promote 00-07 and derived files into the live sample,
       preserving reviewer-owned 08_postprocessing state and publishing
       layout.json last

Mode differences:
  dragen  — sample sheet uses pipeline_type=dragen and the DRAGEN run
            folder as input_dir.
  inhouse — sample sheet uses pipeline_type=nckuh and the in-house sample
            output folder as input_dir.
  CNV/SV AnnotSV output always comes from the pipeline (06_cnv_sv/); a
  sample missing it fails validation instead of falling back to a local
  AnnotSV run.

Nextflow owns cache/re-run decisions.  Existing published files are never
used to skip the workflow; one shared launch/work lineage per pipeline mode
lets -resume reuse valid task outputs across different batch compositions.
Publishing goes to a fresh job staging root so resumed publishDir rules
cannot leave stale live files.

Started by `python3 -m app.workers.dragen_run --job-id … --vcf …`.
"""
from __future__ import annotations

from collections import deque
import argparse
import csv
import fcntl
import json
import os
import re
import signal
import shlex
import shutil
import sqlite3
import subprocess
import sys
import threading
import time
import traceback
from datetime import datetime, timedelta, timezone
from pathlib import Path

from .. import config
from ..config import (NGS_UI_HOME, PIPELINE_OUT_ROOT, REPO_ROOT,
                       TERTIARY_JOBS_DIR)
from ..services import dragen_jobs, mitomap_mito, roh, sample_layout, dragen_cnv_rescue, gba, specialized
from ..services import nextflow_work, tertiary_workspace, postprocessing_log, tertiary_progress
from ..services import parallel_tsv, category_store, flank_rescue


def __getattr__(name):
    # Host-specific Nextflow work root, resolved on each access (settings page).
    if name == "TERTIARY_NF_WORK_ROOT":
        return config.TERTIARY_NF_WORK_ROOT
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def _nf_work_root() -> Path:
    value = globals().get("TERTIARY_NF_WORK_ROOT")
    return Path(value if value is not None else config.TERTIARY_NF_WORK_ROOT)


TERTIARY_NEXTFLOW_CONFIG = Path(os.environ.get(
    "NGS_UI_TERTIARY_CONFIG",
    str(config.TERTIARY_CODE_DIR / "nextflow_tertiary.config"),
))
PIPELINE_CLINVAR_RELEASE = "2026-07-20"

PIPELINE_STAGE_DIRS = (
    "00_prepare",
    "01_vep",
    "02_pangolin",
    "03_acmg",
    "04_mito",
    "05_str",
    "06_cnv_sv",
    "07_pgx",
)
REQUIRED_PIPELINE_STAGE_DIRS = PIPELINE_STAGE_DIRS[:-1]
MANAGED_POSTPROCESSING_NAMES = {
    "layout.json",
    "pipeline_source.json",
    "snv_annotations.sqlite",
    "snv_indel.review.tsv",
    "snv_indel.review.tsv.source.json",
    "snv_gene_index.sqlite",
    "litvar2_annotation.json",
    "snv_acmg_engine.sqlite",
    "clinvar_comparison.json",
    "mito.annotated.tsv",
    "ploidy.vcf.gz",
    "ploidy_qc.txt",
    "cnv.annotated.tsv",
    "sv.annotated.tsv",
} | roh.MANAGED_NAMES | dragen_cnv_rescue.MANAGED_NAMES | gba.MANAGED_NAMES | specialized.MANAGED_NAMES \
  | flank_rescue.MANAGED_NAMES


def _run_automap_for_roh(
    hc_vcf: Path,
    source_sample_id: str,
    *,
    post_dir: Path,
    job_id: str,
) -> tuple[Path | None, Path | None]:
    """Run AutoMap in disposable staged 08 work; return its exact outputs."""
    work_dir = post_dir / f".roh-automap-{job_id}"
    work_dir.mkdir(parents=True, exist_ok=True)
    runner = REPO_ROOT / "scripts" / "run_automap_roh.sh"
    _run(
        ["bash", str(runner), str(hc_vcf), str(work_dir), source_sample_id],
        label=f"AutoMap ROH {source_sample_id}",
        display_cmd=["AutoMap", str(hc_vcf), source_sample_id],
    )
    tsv = work_dir / f"{source_sample_id}.HomRegions.tsv"
    pdf = work_dir / f"{source_sample_id}.HomRegions.pdf"
    return (tsv if tsv.is_file() else None, pdf if pdf.is_file() else None)


def _strip_sid_suffix(sid: str) -> str:
    """Drop the -dragen / -nckuh / -inhouse caller suffix the GUI adds for
    directory disambiguation. Returns sid unchanged when no suffix
    matches."""
    for suf in ("-dragen", "-nckuh", "-inhouse"):
        if sid.endswith(suf):
            return sid[: -len(suf)]
    return sid


def _default_ui_sample_id(sample_id: str, mode: str) -> str:
    sid = (sample_id or "").strip()
    if mode == "dragen":
        return sid if sid.lower().endswith("-dragen") else f"{sid}-dragen"
    if mode == "inhouse":
        sid_l = sid.lower()
        if sid_l.endswith("-nckuh") or sid_l.endswith("-inhouse"):
            return sid
        return f"{sid}-nckuh"
    return sid


def _pipeline_candidate_ids(
    sample_id: str,
    source_sample_id: str = "",
    *,
    include_legacy_aliases: bool = True,
) -> list[str]:
    candidates: list[str] = []
    search_ids = [sample_id]
    if include_legacy_aliases:
        search_ids.append(source_sample_id)
    for sid in search_ids:
        sid = (sid or "").strip()
        if sid and sid not in candidates:
            candidates.append(sid)
    if include_legacy_aliases:
        stripped = _strip_sid_suffix(sample_id or "")
        if stripped and stripped not in candidates:
            candidates.append(stripped)
    return candidates


def _find_pipeline_acmg_tsv(
    *sample_ids: str,
    root: Path | None = None,
) -> Path | None:
    """Look for a v3.1 <SID>.snv_indel.acmg.tsv under production output.

    The UI sample ID may intentionally differ from the source VCF sample
    ID (for example, adding "-dragen" to avoid collisions). The pipeline
    itself must run under the source sample ID because v3.1 composes input
    paths from sample_id + input_dir, so try source IDs first and then the
    UI ID / stripped legacy aliases.
    """
    output_root = Path(root) if root is not None else PIPELINE_OUT_ROOT
    candidates: list[str] = []
    for sid in sample_ids:
        if not sid:
            continue
        if sid not in candidates:
            candidates.append(sid)
    for s in candidates:
        p = output_root / s / "03_acmg" / f"{s}.snv_indel.acmg.tsv"
        if p.is_file():
            return p
        d = output_root / s / "03_acmg"
        if d.is_dir():
            hit = next(d.glob("*.snv_indel.acmg.tsv"), None)
            if hit is not None and hit.is_file():
                return hit
    return None


def _find_pipeline_mito_tsv(
    *sample_ids: str,
    root: Path | None = None,
) -> Path | None:
    """Look for a v3.2 <SID>.mito.tsv under production output."""
    output_root = Path(root) if root is not None else PIPELINE_OUT_ROOT
    candidates: list[str] = []
    for sid in sample_ids:
        if not sid:
            continue
        if sid not in candidates:
            candidates.append(sid)
    for s in candidates:
        p = output_root / s / "04_mito" / f"{s}.mito.tsv"
        if p.is_file():
            return p
        d = output_root / s / "04_mito"
        if d.is_dir():
            hit = next(d.glob("*.mito.tsv"), None)
            if hit is not None and hit.is_file():
                return hit
    return None


def _find_pipeline_str_tsv(
    *sample_ids: str,
    root: Path | None = None,
) -> Path | None:
    """Look for v3.x 05_str/<SID>.str.tsv output."""
    output_root = Path(root) if root is not None else PIPELINE_OUT_ROOT
    candidates: list[str] = []
    for sid in sample_ids:
        if not sid:
            continue
        if sid not in candidates:
            candidates.append(sid)
    for s in candidates:
        p = output_root / s / "05_str" / f"{s}.str.tsv"
        if p.is_file():
            return p
        d = output_root / s / "05_str"
        if d.is_dir():
            hit = next(d.glob("*.str.tsv"), None)
            if hit is not None and hit.is_file():
                return hit
    return None


def _find_pipeline_annotsv_tsv(
    kind: str,
    *sample_ids: str,
    root: Path | None = None,
) -> Path | None:
    """Look for v3.2 06_cnv_sv/<SID>.<kind>.annotated.tsv output."""
    output_root = Path(root) if root is not None else PIPELINE_OUT_ROOT
    candidates: list[str] = []
    for sid in sample_ids:
        if not sid:
            continue
        if sid not in candidates:
            candidates.append(sid)
    for s in candidates:
        p = output_root / s / "06_cnv_sv" / f"{s}.{kind}.annotated.tsv"
        if p.is_file():
            return p
        d = output_root / s / "06_cnv_sv"
        if d.is_dir():
            hit = next(d.glob(f"*.{kind}.annotated.tsv"), None)
            if hit is not None and hit.is_file():
                return hit
    return None


def _find_pipeline_pgx_output(
    *sample_ids: str,
    root: Path | None = None,
) -> Path | None:
    """Return any PGx/PharmCAT-looking output file for a sample.

    The formal PGx output contract is still moving, so this intentionally
    accepts the known plan (`pgx.tsv`) plus common PharmCAT / PGx names.
    """
    output_root = Path(root) if root is not None else PIPELINE_OUT_ROOT
    names = [
        "pgx.tsv",
        "pharmcat.json",
        "pharmcat.tsv",
        "pharmcat.html",
    ]
    globs = [
        "*pgx*.tsv", "*PGx*.tsv", "*pharmcat*.json", "*pharmcat*.tsv",
        "*pharmcat*.html", "*PharmCAT*",
    ]
    subdirs = ["", "07_pgx", "pgx", "PGx", "pharmcat", "PharmCAT"]
    for sid in sample_ids:
        if not sid:
            continue
        sample_root = output_root / sid
        if not sample_root.is_dir():
            continue
        for sub in subdirs:
            d = sample_root / sub if sub else sample_root
            if not d.is_dir():
                continue
            for name in names:
                p = d / name
                if p.is_file():
                    return p
            for pat in globs:
                hit = next((p for p in d.glob(pat) if p.is_file()), None)
                if hit is not None:
                    return hit
    return None


def _find_pipeline_pgx_files(
    *sample_ids: str,
    root: Path | None = None,
) -> dict[str, Path]:
    """Return known 07_pgx files keyed by their UI-side destination name."""
    output_root = Path(root) if root is not None else PIPELINE_OUT_ROOT
    wanted = {
        "pgx.tsv": "*.pgx.tsv",
        "pharmcat.report.json": "*.pharmcat.report.json",
        "outside_calls.tsv": "*.outside_calls.tsv",
        "stellarpgx.tsv": "*.stellarpgx.tsv",
        "optitype.tsv": "*.optitype.tsv",
    }
    found: dict[str, Path] = {}
    for sid in sample_ids:
        if not sid:
            continue
        d = output_root / sid / "07_pgx"
        if not d.is_dir():
            continue
        for dst_name, pattern in wanted.items():
            if dst_name in found:
                continue
            exact = d / f"{sid}.{dst_name}"
            if exact.is_file():
                found[dst_name] = exact
                continue
            hit = next(d.glob(pattern), None)
            if hit is not None and hit.is_file():
                found[dst_name] = hit
    return found


def _find_dragen_ploidy_vcf(source_vcf: str | Path, source_sample_id: str) -> Path | None:
    """Find the DRAGEN ploidy VCF corresponding to one source VCF.

    Candidate names are exact so a directory containing multiple samples
    cannot accidentally donate another sample's karyotype.
    """
    source = Path(source_vcf)
    name = source.name
    stems: list[str] = []
    for suffix in (".hard-filtered.vcf.gz", ".vcf.gz"):
        if name.endswith(suffix):
            stems.append(name[:-len(suffix)])
            break
    if source_sample_id:
        stems.append(str(source_sample_id).strip())
    for stem in dict.fromkeys(value for value in stems if value):
        candidate = source.with_name(f"{stem}.ploidy.vcf.gz")
        if candidate.is_file():
            return candidate
    return None


def _find_nckuh_ploidy_vcf(source_vcf: str | Path, source_sample_id: str) -> Path | None:
    """Find 03_alignment_qc/<source>.ploidy.vcf.gz for an NCKUH ensemble VCF."""
    source = Path(source_vcf)
    sample_root = source.parent.parent if source.parent.name == "04_snv_indel" else source.parent
    qc_dir = sample_root / "03_alignment_qc"
    name = source.name
    stems: list[str] = []
    for suffix in (".ensemble.fixed.vcf.gz", ".vcf.gz"):
        if name.endswith(suffix):
            stems.append(name[:-len(suffix)])
            break
    if source_sample_id:
        stems.append(str(source_sample_id).strip())
    for stem in dict.fromkeys(value for value in stems if value):
        candidate = qc_dir / f"{stem}.ploidy.vcf.gz"
        if candidate.is_file():
            return candidate
    return None


def _find_ploidy_qc_txt(
    ploidy_vcf: Path | None,
    *,
    sample_id: str,
    source_sample_id: str,
) -> Path | None:
    """Locate the future-use ploidy QC text without consuming it in the UI."""
    ids = list(dict.fromkeys(
        value for value in (source_sample_id.strip(), sample_id.strip()) if value
    ))
    if ploidy_vcf is not None:
        directory = ploidy_vcf.parent
        stem = ploidy_vcf.name.removesuffix(".ploidy.vcf.gz")
        for name in (
            f"{stem}.ploidy_qc.txt",
            *(f"{sid}.ploidy_qc.txt" for sid in ids),
            "ploidy_qc.txt",
        ):
            candidate = directory / name
            if candidate.is_file():
                return candidate
    for sid_dir in ids:
        directory = PIPELINE_OUT_ROOT / sid_dir / "00_prepare"
        for source_id in ids:
            candidate = directory / f"{source_id}.ploidy_qc.txt"
            if candidate.is_file():
                return candidate
    return None


def _copy_dragen_ploidy_vcf(
    source_vcf: str | Path,
    source_sample_id: str,
    sample_dir: Path,
    sample_id: str | None = None,
) -> tuple[Path, Path] | None:
    source = _find_dragen_ploidy_vcf(source_vcf, source_sample_id)
    sid = sample_id or (
        sample_dir.parent.name
        if sample_dir.name == sample_layout.POSTPROCESSING_DIRNAME
        else sample_dir.name
    )
    destination = sample_layout.scoped_file(
        sample_dir,
        sid,
        "ploidy.vcf.gz",
        for_write=True,
        force_prefixed=True,
    )
    if source is None:
        # Do not retain a stale karyotype when the same LIS ID is re-run
        # against a DRAGEN source that has no matching ploidy sidecar.
        destination.unlink(missing_ok=True)
        return None
    shutil.copyfile(source, destination)
    return source, destination


def _copy_ploidy_artifacts(
    *,
    mode: str,
    source_vcf: str | Path,
    source_sample_id: str,
    sample_id: str,
    post_dir: Path,
) -> tuple[tuple[Path, Path] | None, tuple[Path, Path] | None]:
    source = (
        _find_dragen_ploidy_vcf(source_vcf, source_sample_id)
        if mode == "dragen"
        else _find_nckuh_ploidy_vcf(source_vcf, source_sample_id)
    )
    vcf_destination = sample_layout.scoped_file(
        post_dir,
        sample_id,
        "ploidy.vcf.gz",
        for_write=True,
        force_prefixed=True,
    )
    copied_vcf = None
    if source is not None:
        shutil.copyfile(source, vcf_destination)
        copied_vcf = (source, vcf_destination)
    else:
        vcf_destination.unlink(missing_ok=True)

    qc_source = _find_ploidy_qc_txt(
        source,
        sample_id=sample_id,
        source_sample_id=source_sample_id,
    )
    qc_destination = sample_layout.scoped_file(
        post_dir,
        sample_id,
        "ploidy_qc.txt",
        for_write=True,
        force_prefixed=True,
    )
    copied_qc = None
    if qc_source is not None:
        shutil.copyfile(qc_source, qc_destination)
        copied_qc = (qc_source, qc_destination)
    else:
        qc_destination.unlink(missing_ok=True)
    return copied_vcf, copied_qc


def _precompute_specialized(jobs: dict[str, dict], workers: int) -> dict[str, dict]:
    """Run ``specialized.prepare_outputs`` for several samples in parallel.

    Each call streams the sample's whole raw SNV TSV in Python (~33 s for a
    WGS), so a batch was ~5 minutes of serial CPU. Calls run in spawned
    processes (the worker may have threads, so no fork) and write only into
    their own job-private post_dir. Returns ``{sid: result}`` for the calls
    that succeeded; the caller computes any missing sample inline, so a
    failure here (pickling, a broken pool, a real error) changes nothing but
    timing -- a genuine error is then raised by the inline call as before.
    """
    if len(jobs) <= 1 or workers <= 1:
        return {}
    import multiprocessing
    from concurrent.futures import ProcessPoolExecutor

    results: dict[str, dict] = {}
    try:
        with ProcessPoolExecutor(max_workers=min(workers, len(jobs)),
                                 mp_context=multiprocessing.get_context("spawn")) as pool:
            futures = {sid: pool.submit(specialized.prepare_outputs, **kwargs)
                       for sid, kwargs in jobs.items()}
            for sid, future in futures.items():
                try:
                    results[sid] = future.result()
                except Exception:  # noqa: BLE001 — recomputed inline by the caller
                    pass
    except Exception:  # noqa: BLE001 — e.g. spawn unavailable; inline fallback
        pass
    return results


def _pipeline_outputs_for(
    sample_id: str,
    source_sample_id: str,
    *,
    require_pgx: bool,
    require_str: bool = True,
    include_legacy_aliases: bool = True,
    root: Path | None = None,
) -> tuple[dict[str, Path], list[str], str]:
    output_root = Path(root) if root is not None else PIPELINE_OUT_ROOT
    outputs: dict[str, Path] = {}
    found_under = ""
    candidate_ids = _pipeline_candidate_ids(
        sample_id,
        source_sample_id,
        include_legacy_aliases=include_legacy_aliases,
    )
    for sid in candidate_ids:
        checks: list[tuple[str, Path | None]] = [
            ("snv_indel.acmg.tsv", _find_pipeline_acmg_tsv(sid, root=output_root)),
            ("mito.tsv", _find_pipeline_mito_tsv(sid, root=output_root)),
            (
                "cnv.annotated.tsv",
                _find_pipeline_annotsv_tsv("cnv", sid, root=output_root),
            ),
            (
                "sv.annotated.tsv",
                _find_pipeline_annotsv_tsv("sv", sid, root=output_root),
            ),
        ]
        if require_str:
            checks.append(("str.tsv", _find_pipeline_str_tsv(sid, root=output_root)))
        if require_pgx:
            checks.append((
                "PGx/PharmCAT",
                _find_pipeline_pgx_output(sid, root=output_root),
            ))
        present = {name: path for name, path in checks if path is not None}
        if not found_under and present:
            found_under = sid
        missing = [name for name, path in checks if path is None]
        if not missing:
            return present, [], sid
    all_names = [
        "snv_indel.acmg.tsv",
        "mito.tsv",
        "cnv.annotated.tsv",
        "sv.annotated.tsv",
    ]
    if require_str:
        all_names.append("str.tsv")
    if require_pgx:
        all_names.append("PGx/PharmCAT")
    missing = []
    for name in all_names:
        if name == "snv_indel.acmg.tsv":
            path = _find_pipeline_acmg_tsv(*candidate_ids, root=output_root)
        elif name == "mito.tsv":
            path = _find_pipeline_mito_tsv(*candidate_ids, root=output_root)
        elif name == "cnv.annotated.tsv":
            path = _find_pipeline_annotsv_tsv(
                "cnv", *candidate_ids, root=output_root
            )
        elif name == "sv.annotated.tsv":
            path = _find_pipeline_annotsv_tsv(
                "sv", *candidate_ids, root=output_root
            )
        elif name == "str.tsv":
            path = _find_pipeline_str_tsv(*candidate_ids, root=output_root)
        else:
            path = _find_pipeline_pgx_output(*candidate_ids, root=output_root)
        if path is None:
            missing.append(name)
        else:
            outputs[name] = path
    return outputs, missing, found_under


def _nextflow_context(samples: list[dict]) -> tuple[Path, Path]:
    """Return the shared cache lineage for one tertiary pipeline mode.

    A Nextflow task hash includes the session ID.  Keeping one launch/session
    lineage per mode therefore lets the same sample/input task resume even
    when the surrounding batch changes.  A mode-wide advisory lock serializes
    access to the session's LevelDB cache.  A migrated lineage keeps using the
    adopted session's original work root because cached task metadata and work
    outputs are both required for resume.
    """
    mode = str(samples[0].get("mode") or "") if samples else ""
    scope = "dragen" if mode == "dragen" else "nckuh"
    context = _nf_work_root() / "contexts" / f"shared-{scope}"
    launch_dir = context / "launch"
    work_dir = context / "work"
    pointer = context / "work-dir.txt"
    try:
        pointed_work = _validated_nf_work_path(
            pointer.read_text(encoding="utf-8").strip(),
            require_exists=True,
        )
    except OSError:
        pointed_work = None
    if pointed_work is not None:
        work_dir = pointed_work
    return launch_dir, work_dir


def _command_option(command: list[str], name: str) -> str:
    for index, token in enumerate(command):
        if token == name and index + 1 < len(command):
            return command[index + 1]
        if token.startswith(f"{name}="):
            return token.split("=", 1)[1]
    return ""


def _history_command_samples(command: list[str]) -> set[str]:
    sample_ids: set[str] = set()
    direct = _command_option(command, "--sample_id")
    if direct:
        sample_ids.add(direct)
    samplesheet_value = _command_option(command, "--samplesheet")
    if not samplesheet_value:
        return sample_ids
    samplesheet = Path(samplesheet_value)
    try:
        with samplesheet.open(newline="", encoding="utf-8") as handle:
            for row in csv.DictReader(handle):
                sample_id = str(row.get("sample_id") or "").strip()
                if sample_id:
                    sample_ids.add(sample_id)
    except OSError:
        pass
    return sample_ids


def _validated_nf_work_path(
    value: str | Path,
    *,
    relative_to: Path | None = None,
    require_exists: bool,
) -> Path | None:
    raw = str(value).strip()
    if not raw:
        return None
    path = Path(raw)
    if not path.is_absolute():
        path = (relative_to or _nf_work_root()) / path
    try:
        resolved = path.resolve()
        work_root = _nf_work_root().resolve()
        if not resolved.is_relative_to(work_root):
            return None
        if require_exists and not resolved.is_dir():
            return None
    except OSError:
        return None
    return resolved


def _write_shared_work_pointer(launch_dir: Path, work_dir: Path) -> None:
    context = Path(launch_dir).parent
    validated = _validated_nf_work_path(work_dir, require_exists=True)
    if validated is None:
        raise RuntimeError(f"unsafe or missing shared Nextflow work root: {work_dir}")
    context.mkdir(parents=True, exist_ok=True)
    pointer = context / "work-dir.txt"
    temporary = context / f".work-dir.{os.getpid()}.tmp"
    temporary.write_text(str(validated) + "\n", encoding="utf-8")
    temporary.replace(pointer)


def _seed_shared_nextflow_context(
    samples: list[dict],
    *,
    launch_dir: Path,
) -> tuple[str, Path] | None:
    """Adopt one previous session when creating a mode-wide cache lineage.

    Cache entries from different session IDs cannot be merged because the
    session ID participates in every task hash.  Choose the prior session with
    the greatest overlap with the requested samples, preferring a successful
    and then newer run, and preserve its original work directories.
    """
    target_nf = Path(launch_dir) / ".nextflow"
    if (target_nf / "history").is_file():
        return None
    mode = str(samples[0].get("mode") or "") if samples else ""
    expected_pipeline_type = "dragen" if mode == "dragen" else "nckuh"
    requested_ids = {
        str(value)
        for sample in samples
        for value in (sample.get("sample_id"), sample.get("source_sample_id"))
        if value
    }
    candidate_nf_roots: list[Path] = [REPO_ROOT / ".nextflow"]
    contexts = _nf_work_root() / "contexts"
    if contexts.is_dir():
        for candidate_launch in sorted(contexts.glob("*/launch")):
            candidate_nf = candidate_launch / ".nextflow"
            if candidate_nf != target_nf:
                candidate_nf_roots.append(candidate_nf)

    candidates: list[tuple[int, int, str, str, str, Path, Path]] = []
    for source_nf in candidate_nf_roots:
        history = source_nf / "history"
        try:
            lines = history.read_text(encoding="utf-8").splitlines()
        except OSError:
            continue
        for line in lines:
            fields = line.split("\t", 6)
            if len(fields) != 7 or fields[3] not in {"OK", "ERR"}:
                continue
            session_id = fields[5].strip()
            source_cache = source_nf / "cache" / session_id
            if not session_id or not source_cache.is_dir():
                continue
            try:
                command = shlex.split(fields[6])
            except ValueError:
                continue
            source_work = _validated_nf_work_path(
                _command_option(command, "-work-dir"),
                relative_to=source_nf.parent,
                require_exists=True,
            )
            if source_work is None:
                continue
            pipeline_type = _command_option(command, "--pipeline_type").lower()
            prior_samples = _history_command_samples(command)
            overlap = len(requested_ids & prior_samples)
            if pipeline_type:
                accepted_pipeline_types = {expected_pipeline_type}
                if expected_pipeline_type == "nckuh":
                    accepted_pipeline_types.add("inhouse")
                if pipeline_type not in accepted_pipeline_types:
                    continue
            elif overlap == 0:
                # Legacy --sample_id runs did not record pipeline_type. Only
                # adopt one when its sample identity matches this request.
                continue
            candidates.append((
                overlap,
                1 if fields[3] == "OK" else 0,
                fields[0],
                line,
                session_id,
                source_nf,
                source_work,
            ))
    if not candidates:
        return None

    (
        _overlap,
        _success,
        _timestamp,
        line,
        session_id,
        source_nf,
        source_work,
    ) = max(
        candidates,
        key=lambda item: (item[0], item[1], item[2]),
    )
    source_cache = source_nf / "cache" / session_id
    target_cache = target_nf / "cache" / session_id
    try:
        target_cache.parent.mkdir(parents=True, exist_ok=True)
        shutil.copytree(source_cache, target_cache)
        (target_nf / "history").write_text(line + "\n", encoding="utf-8")
    except OSError as exc:
        shutil.rmtree(target_nf, ignore_errors=True)
        _log(f"[nextflow] shared cache seed skipped: {exc}")
        return None
    return session_id, source_work


def _acquire_nextflow_cache_lock(
    mode: str,
    *,
    blocking: bool = True,
) -> object:
    """Serialize access to one mode-wide Nextflow session cache."""
    scope = "dragen" if mode == "dragen" else "nckuh"
    path = dragen_jobs.nextflow_cache_lock_path(scope)
    path.parent.mkdir(parents=True, exist_ok=True)
    handle = path.open("a+", encoding="utf-8")
    operation = fcntl.LOCK_EX | (0 if blocking else fcntl.LOCK_NB)
    try:
        fcntl.flock(handle.fileno(), operation)
    except BaseException:
        handle.close()
        raise
    handle.seek(0)
    handle.truncate()
    handle.write(f"pid={os.getpid()} acquired_at={_now()}\n")
    handle.flush()
    return handle


def _release_nextflow_cache_lock(handle: object | None) -> None:
    if handle is None:
        return
    try:
        fcntl.flock(handle.fileno(), fcntl.LOCK_UN)
    except OSError:
        pass
    try:
        handle.close()
    except OSError:
        pass


def _acquire_sample_locks(sample_ids: list[str]) -> list[object]:
    """Hold non-blocking advisory locks for every UI sample in a job."""
    lock_dir = TERTIARY_JOBS_DIR / ".sample_locks"
    lock_dir.mkdir(parents=True, exist_ok=True)
    handles: list[object] = []
    try:
        for sample_id in sorted(set(sample_ids)):
            handle = (lock_dir / f"{sample_id}.lock").open("a+", encoding="utf-8")
            try:
                fcntl.flock(handle.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError as exc:
                handle.close()
                raise RuntimeError(
                    f"tertiary analysis is already running for {sample_id}"
                ) from exc
            handle.seek(0)
            handle.truncate()
            handle.write(f"pid={os.getpid()} acquired_at={_now()}\n")
            handle.flush()
            handles.append(handle)
        return handles
    except BaseException:
        _release_sample_locks(handles)
        raise


def _release_sample_locks(handles: list[object]) -> None:
    for handle in reversed(handles):
        try:
            fcntl.flock(handle.fileno(), fcntl.LOCK_UN)
        except OSError:
            pass
        try:
            handle.close()
        except OSError:
            pass


def _prepare_job_staging(job_id: str, scope: str) -> tuple[Path, Path, Path]:
    # Compute on the work disk. Publication and rollback must stay together
    # on the destination disk, where os.replace remains atomic.
    staging_root = tertiary_workspace.runtime_paths(_nf_work_root(), scope, job_id)['stage']
    publication_root = PIPELINE_OUT_ROOT / '.staging' / job_id
    rollback_root = PIPELINE_OUT_ROOT / '.rollback' / job_id
    paths = (staging_root, publication_root, rollback_root)
    if any(_path_exists(path) for path in paths):
        raise RuntimeError(f"job staging already exists: {job_id}")
    created = []
    try:
        for path in paths:
            path.mkdir(parents=True, exist_ok=False)
            created.append(path)
    except BaseException:
        for path in reversed(created):
            shutil.rmtree(path, ignore_errors=True)
        raise
    return paths


def _validate_staged_sample(
    staging_root: Path,
    source_sample_id: str,
    *,
    require_pgx: bool,
) -> dict[str, Path]:
    sample_dir = staging_root / source_sample_id
    required_dirs = list(REQUIRED_PIPELINE_STAGE_DIRS)
    if require_pgx:
        required_dirs.append("07_pgx")
    missing_dirs = [name for name in required_dirs if not (sample_dir / name).is_dir()]
    if missing_dirs:
        raise RuntimeError(
            f"nextflow staging output for {source_sample_id} is missing director"
            f"{'y' if len(missing_dirs) == 1 else 'ies'}: {', '.join(missing_dirs)}"
        )
    outputs, missing, found_under = _pipeline_outputs_for(
        source_sample_id,
        source_sample_id,
        require_pgx=require_pgx,
        require_str=True,
        include_legacy_aliases=False,
        root=staging_root,
    )
    if missing or found_under != source_sample_id:
        detail = ", ".join(missing) if missing else "unexpected sample directory"
        raise RuntimeError(
            f"nextflow staging output validation failed for {source_sample_id}: {detail}"
        )
    return outputs


def _sqlite_set_meta(path: Path, key: str, value: str) -> None:
    if not path.is_file():
        return
    with sqlite3.connect(path) as conn:
        conn.execute(
            "INSERT OR REPLACE INTO meta(key, value) VALUES (?, ?)",
            (key, value),
        )
        conn.commit()


def _rebase_staged_derived_paths(
    *,
    sample_id: str,
    stage_post_dir: Path,
    final_raw_tsv: Path,
    final_post_dir: Path,
    source_sample_dir: Path | None = None,
) -> None:
    """Make staged SQLite/JSON signatures valid after live promotion."""
    final_raw = str(final_raw_tsv.absolute())
    overlay = stage_post_dir / f"{sample_id}.snv_annotations.sqlite"
    gene_index = stage_post_dir / f"{sample_id}.snv_gene_index.sqlite"
    _sqlite_set_meta(overlay, "source_path", final_raw)
    _sqlite_set_meta(gene_index, "source_path", final_raw)

    manifest = stage_post_dir / f"{sample_id}.snv_indel.review.tsv.source.json"
    if manifest.is_file():
        payload = json.loads(manifest.read_text(encoding="utf-8"))
        overlay_sig = payload.get("overlay")
        if isinstance(overlay_sig, dict) and overlay_sig.get("exists"):
            overlay_stat = overlay.stat()
            overlay_sig["path"] = str(
                (final_post_dir / f"{sample_id}.snv_annotations.sqlite").absolute()
            )
            overlay_sig["mtime_ns"] = overlay_stat.st_mtime_ns
            overlay_sig["size"] = overlay_stat.st_size
            overlay_sig["current"] = True
        tmp = manifest.with_suffix(manifest.suffix + ".tmp")
        tmp.write_text(
            json.dumps(payload, ensure_ascii=False, indent=2),
            encoding="utf-8",
        )
        os.replace(tmp, manifest)

    rescue_manifest = stage_post_dir / f"{sample_id}.{dragen_cnv_rescue.MANIFEST_NAME}"
    if rescue_manifest.is_file():
        payload = json.loads(rescue_manifest.read_text(encoding="utf-8"))
        baseline = payload.get("inputs", {}).get("base_tsv")
        if baseline:
            origin = source_sample_dir or stage_post_dir.parent
            relative = Path(baseline["path"]).relative_to(origin.resolve())
            baseline["path"] = str((final_post_dir.parent / relative).absolute())
            tmp = rescue_manifest.with_suffix(".json.tmp")
            tmp.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
            os.replace(tmp, rescue_manifest)


def _path_exists(path: Path) -> bool:
    return path.exists() or path.is_symlink()


@category_store.serialized
def _promote_staged_generation(
    *,
    sample_id: str,
    staged_sample_dir: Path,
    live_sample_dir: Path,
    rollback_sample_dir: Path,
) -> list[tuple[Path | None, Path, Path]]:
    """Promote validated 00-07 + derived state with rollback on failure.

    Reviewer-owned files stay in the existing live 08_postprocessing
    directory.  Only worker-managed prefixed artifacts are replaced, and the
    new layout marker is the final rename in the transaction.
    """
    staged_post = staged_sample_dir / sample_layout.POSTPROCESSING_DIRNAME
    live_post = live_sample_dir / sample_layout.POSTPROCESSING_DIRNAME
    backup_post = rollback_sample_dir / sample_layout.POSTPROCESSING_DIRNAME
    live_sample_dir.mkdir(parents=True, exist_ok=True)
    live_post.mkdir(parents=True, exist_ok=True)
    rollback_sample_dir.mkdir(parents=True, exist_ok=True)

    promoted_legacy = sample_layout.promote_state_tree_in_directory_to_v3(
        live_post,
        sample_id,
        exclude_names=MANAGED_POSTPROCESSING_NAMES,
    )
    if promoted_legacy:
        _log(
            f"[layout] {sample_id}: copied {len(promoted_legacy)} legacy "
            "reviewer/analysis state file(s) to v3 names"
        )

    operations: list[tuple[Path | None, Path, Path]] = []

    def replace(new_path: Path | None, live_path: Path, backup_path: Path) -> None:
        backup_path.parent.mkdir(parents=True, exist_ok=True)
        if _path_exists(live_path):
            os.replace(live_path, backup_path)
        operations.append((new_path, live_path, backup_path))
        if new_path is not None:
            if not _path_exists(new_path):
                raise RuntimeError(f"staged promotion source disappeared: {new_path}")
            live_path.parent.mkdir(parents=True, exist_ok=True)
            os.replace(new_path, live_path)

    marker_name = f"{sample_id}.layout.json"
    try:
        for name in PIPELINE_STAGE_DIRS:
            staged = staged_sample_dir / name
            replace(
                staged if staged.is_dir() else None,
                live_sample_dir / name,
                rollback_sample_dir / name,
            )

        for name in sorted(MANAGED_POSTPROCESSING_NAMES - {"layout.json"}):
            staged = staged_post / f"{sample_id}.{name}"
            replace(
                staged if staged.is_file() else None,
                live_post / f"{sample_id}.{name}",
                backup_post / f"{sample_id}.{name}",
            )

        # Activation marker is deliberately last.
        replace(
            staged_post / marker_name,
            live_post / marker_name,
            backup_post / marker_name,
        )
    except BaseException:
        _rollback_promotion_operations(operations)
        raise
    return operations


@category_store.serialized
def _rollback_promotion_operations(
    operations: list[tuple[Path | None, Path, Path]],
) -> None:
    failures = []
    for new_path, live_path, backup_path in reversed(operations):
        try:
            if _path_exists(live_path):
                if new_path is not None:
                    new_path.parent.mkdir(parents=True, exist_ok=True)
                    os.replace(live_path, new_path)
                elif live_path.is_dir() and not live_path.is_symlink():
                    shutil.rmtree(live_path)
                else:
                    live_path.unlink(missing_ok=True)
            if _path_exists(backup_path):
                live_path.parent.mkdir(parents=True, exist_ok=True)
                os.replace(backup_path, live_path)
        except OSError as error:
            failures.append(f'{live_path}: {error}')
    if failures:
        raise RuntimeError('Publication rollback incomplete; keep backup files: ' + '; '.join(failures))


def _pipeline_input_dir(vcf: Path, mode: str) -> Path:
    """Return the sample-sheet input_dir for the v3.1 pipeline."""
    if mode == "dragen":
        # guide v3.1: {input_dir}/vcf.gz/{sample_id}.hard-filtered.vcf.gz
        return vcf.parent.parent if vcf.parent.name == "vcf.gz" else vcf.parent
    # guide v3.1: {input_dir}/04_snv_indel/{sample_id}.ensemble.fixed.vcf.gz
    if vcf.parent.name == "04_snv_indel" and len(vcf.parents) >= 2:
        return vcf.parents[1]
    return vcf.parent


def _write_samplesheet(
    job_id: str,
    *,
    samples: list[dict],
) -> Path:
    """Create a v3.1 sample sheet for the selected source VCFs."""
    path = TERTIARY_JOBS_DIR / job_id / "samplesheet.csv"
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=["sample_id", "pipeline_type", "input_dir", "seq_type", "hpo"],
        )
        writer.writeheader()
        for sample in samples:
            mode = sample["mode"]
            writer.writerow({
                "sample_id": sample["source_sample_id"],
                "pipeline_type": "dragen" if mode == "dragen" else "nckuh",
                "input_dir": str(_pipeline_input_dir(Path(sample["vcf_path"]), mode)),
                "seq_type": sample["seq_type"],
                "hpo": "",
            })
    return path


def _validate_acmg_tsv(
    path: Path,
    *,
    strict_v31: bool,
    expect_academic_dbnsfp: bool | None = None,
) -> None:
    """Catch stale/partial tertiary outputs before copying them into UI."""
    try:
        header = path.open(encoding="utf-8").readline().rstrip("\n").split("\t")
    except OSError as e:
        raise RuntimeError(f"cannot read pipeline TSV: {path}") from e
    required = {
        "CHROM", "POS", "REF", "ALT",
        "GENE", "TRANSCRIPT", "TRANSCRIPT_TYPE", "HGVS_C", "HGVS_P",
        "CONSEQUENCE", "IMPACT",
        "HGNC_ID", "ACMG_CRITERIA", "ACMG_SCORE", "ACMG_CLASS", "ACMG_NOTES",
    }
    missing = sorted(required - set(header))
    if missing:
        raise RuntimeError(
            f"pipeline TSV missing required columns: {', '.join(missing)}"
        )
    is_current_transcript_schema = "MANE_ALL" not in header
    expected_cols = 82
    schema_label = (
        "v3.8 transcript schema"
        if is_current_transcript_schema
        else "legacy MANE_ALL schema"
    )
    if strict_v31 and is_current_transcript_schema and "STRAND_BIAS" not in header:
        raise RuntimeError("pipeline TSV v3.8 schema is missing STRAND_BIAS")
    current_required = {
        "CLINGEN_VCEP_CLASS", "CLINGEN_VCEP_CRITERIA", "CLINGEN_VCEP_PANEL",
        "REVEL", "MUTPRED2", "MUTPRED2_PRED", "VEST4", "CADD_PHRED",
        "DBNSFP_VERSION", "CLINGEN_AGREEMENT", "PVS1_STRENGTH", "PVS1_REASON",
        "HAPLOID_HET",
    }
    if strict_v31:
        missing_current = sorted(current_required - set(header))
        if missing_current:
            raise RuntimeError(
                "pipeline TSV is not v3.8; missing columns: "
                + ", ".join(missing_current)
                + "; a pre-v3.8 Nextflow -resume cache may have been reused. "
                + "After deploying the updated tertiary scripts, clean the "
                + "tertiary Nextflow cache once and rerun this sample."
            )
    if strict_v31 and len(header) < expected_cols:
        raise RuntimeError(
            f"pipeline TSV has {len(header)} columns; {schema_label} expects at least {expected_cols}"
        )
    if len(header) != expected_cols:
        _log(
            f"[validate] warning: pipeline TSV has {len(header)} columns "
            f"({schema_label}: {expected_cols})"
        )
    if strict_v31 and expect_academic_dbnsfp is not None:
        try:
            with path.open(encoding="utf-8") as handle:
                handle.readline()
                first = handle.readline().rstrip("\n").split("\t")
            if not first or first == [""]:
                raise IndexError
        except (OSError, IndexError) as exc:
            raise RuntimeError(f"pipeline TSV has no data rows: {path}") from exc
        version_index = header.index("DBNSFP_VERSION")
        actual = first[version_index].strip() if version_index < len(first) else ""
        expected = "5.3a" if expect_academic_dbnsfp else "4.9c"
        if actual != expected:
            raise RuntimeError(
                f"pipeline DBNSFP_VERSION={actual or '(blank)'}; expected {expected} "
                f"for research_only={expect_academic_dbnsfp}"
            )


def _ensure_pipeline_annotation_versions(path: Path) -> Path:
    """Record the fixed ClinVar release for current Nextflow output."""
    suffix = ".snv_indel.acmg.tsv"
    source_name = path.name[:-len(suffix)] if path.name.endswith(suffix) else path.stem
    sidecar = path.with_name(f"{source_name}.annotation_versions.json")
    try:
        existing = json.loads(sidecar.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        existing = {}
    payload = existing if isinstance(existing, dict) else {}
    payload["schema_version"] = payload.get("schema_version") or 1
    payload["pipeline_schema"] = "v3.8"
    databases = payload.setdefault("databases", {})
    if not isinstance(databases, dict):
        databases = payload["databases"] = {}
    clinvar = databases.setdefault("clinvar", {})
    if not isinstance(clinvar, dict):
        clinvar = databases["clinvar"] = {}
    clinvar["release_date"] = PIPELINE_CLINVAR_RELEASE
    clinvar["source"] = "Nextflow v3.8 fixed release"
    tmp = sidecar.with_suffix(sidecar.suffix + ".tmp")
    tmp.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
    os.replace(tmp, sidecar)
    return sidecar


def _sample_from_args(args: argparse.Namespace) -> dict:
    mode = args.mode
    return {
        "mode": mode,
        "vcf_path": args.vcf,
        "sample_id": args.sample,
        "source_sample_id": args.source_sample,
        "seq_type": "WGS" if mode == "dragen" else "WES",
        "mito_vcf": args.mito_vcf,
    }


def _normalize_seq_type(value: str | None, *, default: str) -> str:
    v = (value or "").strip().upper()
    if v in {"WES", "WGS"}:
        return v
    return default


def _load_samples(args: argparse.Namespace) -> list[dict]:
    if args.batch_json:
        raw = json.loads(Path(args.batch_json).read_text(encoding="utf-8"))
        samples = raw.get("samples") if isinstance(raw, dict) else raw
        if not isinstance(samples, list) or not samples:
            raise ValueError("--batch-json must contain a non-empty samples list")
    else:
        samples = [_sample_from_args(args)]

    out: list[dict] = []
    for sample in samples:
        if not isinstance(sample, dict):
            raise ValueError("batch sample must be an object")
        mode = (sample.get("mode") or args.mode or "dragen").strip()
        if mode not in ("dragen", "inhouse"):
            raise ValueError(f"unknown mode in batch: {mode}")
        sample_id = _default_ui_sample_id((sample.get("sample_id") or "").strip(), mode)
        source_sample_id = (sample.get("source_sample_id") or "").strip()
        vcf_path = (sample.get("vcf_path") or sample.get("vcf") or "").strip()
        if not sample_id or not source_sample_id or not vcf_path:
            raise ValueError("batch sample requires sample_id, source_sample_id, and vcf_path")
        out.append({
            "mode": mode,
            "vcf_path": vcf_path,
            "sample_id": sample_id,
            "source_sample_id": source_sample_id,
            "seq_type": _normalize_seq_type(
                sample.get("seq_type"),
                default=("WGS" if mode == "dragen" else "WES"),
            ),
            "mito_vcf": (sample.get("mito_vcf") or "").strip(),
        })
    modes = {s["mode"] for s in out}
    if len(modes) != 1:
        raise ValueError("batch samples must all use the same mode/pipeline_type")
    return out


def _track_pipeline_source(
    sample_id: str,
    sample_dir: Path,
    source: Path,
    *,
    source_sample_id: str,
    source_vcf_path: str,
    pipeline_type: str,
    seq_type: str = "",
    research_only: bool | None = None,
    job_id: str = "",
    published_source: Path | None = None,
) -> None:
    """Write a small audit record so the reviewer (and a future
    re-sync endpoint) can tell where the SNV TSV originated.
    Lives alongside sample_metadata.json so register() doesn't
    accidentally clobber it.
    """
    try:
        mtime = source.stat().st_mtime
    except OSError:
        mtime = None
    try:
        source_vcf_size = Path(source_vcf_path).stat().st_size
    except OSError:
        source_vcf_size = 0
    rec = {
        "source_vcf_size": source_vcf_size,
        "source_path":  str(published_source or source),
        "source_mtime": mtime,
        "source_sample_id": source_sample_id,
        "source_vcf_path": source_vcf_path,
        "pipeline_type": pipeline_type,
        "seq_type": seq_type,
        "research_only": research_only,
        "job_id": job_id,
        "annotated_at": _now(),
    }
    sample_layout.scoped_file(
        sample_dir,
        sample_id,
        "pipeline_source.json",
        for_write=True,
        force_prefixed=True,
    ).write_text(
        json.dumps(rec, indent=2, ensure_ascii=False),
        encoding="utf-8",
    )


TAIPEI_TZ = timezone(timedelta(hours=8))


def _now():
    return datetime.now(TAIPEI_TZ).strftime("%Y-%m-%d %H:%M:%S")


def _load_secrets() -> None:
    """Populate os.environ from $NGS_UI_HOME/secrets.env if present.

    uvicorn runs under systemd and doesn't inherit interactive shell
    `export`s. Optional subprocess integrations such as the review-filtered
    GeneBe live fallback therefore load credentials from this file. It uses
    plain KEY=VAL lines (no quoting, no expansion), is git-ignored and should
    be mode 0600. Values already in os.environ win, so systemd Environment=
    can still override them.
    """
    path = NGS_UI_HOME / "secrets.env"
    if not path.is_file():
        return
    for raw in path.read_text().splitlines():
        line = raw.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        k, v = line.split("=", 1)
        k = k.strip()
        v = v.strip().strip('"').strip("'")
        if k and k not in os.environ:
            os.environ[k] = v


# The progress ticker thread and the main thread both read-modify-write
# state.json; serialise every worker-side update.
_STATE_LOCK = threading.RLock()


def _timing_profile_path() -> Path:
    """This host's learned timings (DGX speed differs from DGM)."""
    return TERTIARY_JOBS_DIR / f"_timing_profile.{config.HOST_ROLE}.json"


def _load_timing_profile() -> dict:
    """This host's profile; before its first run, the shared one from v10.101."""
    path = _timing_profile_path()
    if path.is_file():
        return tertiary_progress.load_profile(path)
    return tertiary_progress.load_profile(TERTIARY_JOBS_DIR / "_timing_profile.json")


def _monotonic_progress(st: dict, kw: dict) -> None:
    if "prs_progress_pct" in kw and "progress_pct" not in kw:
        kw["progress_pct"] = kw["prs_progress_pct"]
    if "progress_pct" in kw:
        kw["progress_pct"] = max(
            float(st.get("progress_pct") or 0),
            float(kw.get("progress_pct") or 0),
        )


def _update(job_id: str, **kw) -> None:
    with _STATE_LOCK:
        st = dragen_jobs.load_state(job_id) or {}
        _monotonic_progress(st, kw)
        st.update(kw)
        dragen_jobs.save_state(job_id, st)


def _log(message: str = "") -> None:
    """Write worker events with the same leading Taipei timestamp."""
    print(f"[{_now()}] {message}".rstrip(), flush=True)


def _set_step(job_id: str, step: str, *, log_transition=True, **kw) -> None:
    """Persist and log step transitions for post-run timing analysis."""
    now = _now()
    with _STATE_LOCK:
        st = dragen_jobs.load_state(job_id) or {}
        _monotonic_progress(st, kw)
        history = list(st.get("step_history") or [])
        history.append({"step": step, "started_at": now})
        st.update(kw)
        st.update(step=step, step_started_at=now, step_history=history)
        dragen_jobs.save_state(job_id, st)
    if log_transition:
        _log(f"[step] {step}")


def _record_nextflow_step(
    job_id: str,
    slug: str,
    process: str,
    event: str,
    *,
    elapsed: float | None = None,
    done: int | None = None,
    total: int | None = None,
) -> None:
    now = _now()
    with _STATE_LOCK:
        _record_nextflow_step_locked(job_id, slug, process, event, now,
                                     elapsed=elapsed, done=done, total=total)


def _record_nextflow_step_locked(job_id, slug, process, event, now, *, elapsed, done, total) -> None:
    st = dragen_jobs.load_state(job_id) or {}
    history = list(st.get("nextflow_step_history") or [])
    item = {
        "step": slug,
        "process": process,
        "event": event,
        "at": now,
    }
    if done is not None:
        item["done"] = done
    if total is not None:
        item["total"] = total
    if elapsed is not None:
        item["elapsed_seconds"] = round(elapsed, 1)
    history.append(item)
    st["nextflow_step_history"] = history
    dragen_jobs.save_state(job_id, st)


def _run(
    cmd: list[str],
    *,
    label: str,
    on_line=None,
    display_cmd: list[str] | None = None,
    cwd: Path | None = None,
    post_sample: str | None = None,
    post_step: str = 'postprocessing',
    raw_log: Path | None = None,
    quiet: bool = False,
) -> None:
    """Stream a subprocess's stdout/stderr into this worker's stdout
    (which is already redirected to log.txt by dragen_jobs.start_job).
    Raises on non-zero exit so the outer try/except records failure.

    ``quiet`` (requires ``raw_log``): the output goes only to ``raw_log``;
    the caller writes its own compact lines to the job log.
    """
    started = time.monotonic()
    quiet = quiet and raw_log is not None
    summary = postprocessing_log.Summary(post_sample, post_step, _log) if post_sample else None
    tail: deque = deque(maxlen=40)
    details = None
    if raw_log is not None:
        raw_log.parent.mkdir(parents=True, exist_ok=True)
        details = raw_log.open('a', encoding='utf-8', buffering=1)
        details.write(f'\n[{_now()}] {label}\n$ {shlex.join(display_cmd or cmd)}\n')
    if quiet:
        pass
    elif summary:
        summary.start(detail=f'tool_log={raw_log.name}' if raw_log else '')
    else:
        _log()
        _log(f"========================= [{label}] =========================")
        _log("$ " + " ".join(display_cmd or cmd))
    try:
        proc = subprocess.Popen(
            cmd,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            errors="replace",
            bufsize=1,
            cwd=str(cwd) if cwd is not None else None,
            pass_fds=nextflow_work.inherited_fds(),
        )
    except BaseException:
        if details: details.close()
        if summary: summary.finish(127)
        raise
    assert proc.stdout is not None
    try:
        for line in proc.stdout:
            if details: details.write(line)
            tail.append(line.strip())
            suffix = (on_line(line) or '') if on_line is not None else ''
            if quiet:
                continue
            if summary:
                summary.feed(line)
            elif suffix:
                print(line.rstrip("\n") + suffix, flush=True)
            else:
                print(line, end="", flush=True)
        proc.wait()
    finally:
        if details: details.close()
    elapsed = time.monotonic() - started
    if quiet:
        failure = (postprocessing_log.failure_detail('\n'.join(tail), f'exit={proc.returncode}')
                   if proc.returncode else '')
    else:
        failure = summary.finish(proc.returncode) if summary else ''
    if not summary and not quiet:
        _log(f"[command] {label} finished exit={proc.returncode} elapsed={elapsed:.1f}s")
    if proc.returncode != 0:
        raise RuntimeError(f"{label} failed (exit {proc.returncode})" + (f': {failure}' if failure else ''))


def _run_cnv_rescue_for_sample(*, mode: str, sample: dict, base_tsv: Path,
                               post_dir: Path, scripts: Path, on_line=None, job_id=None) -> None:
    if mode != "dragen":
        return
    # Reannotate integrated PASS + Rule B CNVs (pipeline 06_cnv_sv stays the baseline).
    # The 06 TSV supplies legacy IDs only, never annotations or eligibility.
    _run(
        [sys.executable, str(scripts / "rescue_dragen_cnv.py"),
         "--dragen-vcf", sample["vcf_path"], "--base-tsv", str(base_tsv),
         "--post-dir", str(post_dir), "--sample", sample["sample_id"],
         "--source-sample", sample["source_sample_id"]],
        label=f"DRAGEN integrated CNV annotation {sample['sample_id']}", on_line=on_line,
        post_sample=sample['sample_id'], post_step='cnv-rescue',
        raw_log=TERTIARY_JOBS_DIR/job_id/'postprocessing.log' if job_id else None,
    )


def _record_gpn_completion(job_id: str, sample_id: str, post_dir: Path, research_only: bool) -> None:
    """Optional predictor failure is visible in the tertiary result, status recorded before publication."""
    path = post_dir / f'{sample_id}.snv_indel.review.tsv.source.json'
    try:
        payload = json.loads(path.read_text(encoding='utf-8'))
    except (OSError, json.JSONDecodeError):
        payload = {}
    statuses = {name:(payload.get(name+'_annotation') or {}).get('status','not_reported')
                for name in ('gpn_msa','gpn_star','gpn_star_v')}
    required = ('gpn_msa','gpn_star','gpn_star_v') if research_only else ('gpn_msa',)
    labels = {'gpn_msa':'GPN-MSA','gpn_star':'GPN-Star M','gpn_star_v':'GPN-Star V'}
    warnings = [f'{sample_id}: {labels[name]} 未完成（{statuses[name]}）'
                for name in required if statuses[name] != 'complete']
    if type(payload.get('gpn_star_research_only')) is not bool or payload['gpn_star_research_only'] != research_only:
        raise RuntimeError('Post-processing Research-only flag does not match this job')
    state = dragen_jobs.load_state(job_id) or {}
    results = {**state.get('gpn_annotations', {}), sample_id:statuses}
    notes = list(dict.fromkeys([*state.get('annotation_warnings', []), *warnings]))
    _update(job_id, gpn_annotations=results, annotation_warnings=notes)
    _log(f'[gpn-completion] {sample_id}: Research-only={research_only}; {statuses}')
    for warning in warnings:
        _log('[gpn-warning] '+warning)


_POSTPROC_MARKER_RE = re.compile(
    r"\[(post-processing-step|sample-step)]\s+([a-z0-9-]+)\s+(start|done)"
    r"(?:\s+sample=(\S+))?(?:.*?elapsed=([\d.]+)s)?"
)


def _postprocessing_chunks(samples: list[dict], raw_tsv_by_sid: dict[str, Path]) -> list[list[dict]]:
    """Group samples so one chunk's working TSVs fit the scratch budget.

    Each chunk copies every member's raw TSV to a disposable working TSV and
    keeps them until the chunk finishes. ``NGS_UI_POSTPROC_CHUNK_GB`` (default
    40) bounds that; a WES batch normally fits in one chunk, large WGS TSVs
    split into several. A sample larger than the budget gets its own chunk.
    """
    try:
        budget = float(os.environ.get("NGS_UI_POSTPROC_CHUNK_GB", "40")) * 1024 ** 3
    except ValueError:
        budget = 40 * 1024 ** 3
    chunks: list[list[dict]] = []
    used = 0.0
    for sample in samples:
        try:
            size = raw_tsv_by_sid[sample["sample_id"]].stat().st_size
        except OSError:
            size = 0
        if chunks and used + size <= budget:
            chunks[-1].append(sample)
            used += size
        else:
            chunks.append([sample])
            used = size
    return chunks


def _record_timing_profile(
    *,
    pipeline_type: str,
    sample_kinds: list[str],
    trace_path: Path,
    nextflow_elapsed: float | None,
    postprocessing_elapsed: float | None,
    promote_elapsed: float | None,
    pp_progress: "tertiary_progress.PostprocessingProgress | None",
    flank_rescue_count: int = 0,
    flank_rescue_elapsed: float | None = None,
) -> None:
    """Learn per-process / per-step / per-phase durations for the progress bar.

    Only homogeneous batches (one pipeline_type + seq_type) update the
    profile: trace rows carry no sample tag, so a mixed WES/WGS batch cannot
    be attributed. Phase and batch-step times are stored as (batch size,
    seconds) observations for the ``fixed + per_sample * n`` fit; cached
    Nextflow work is excluded by expected time, not task count. Never fails
    the job.
    """
    kinds = set(sample_kinds)
    if len(kinds) != 1 or not sample_kinds:
        _log("[progress] timing profile not updated (mixed WES/WGS batch)")
        return
    kind = next(iter(kinds))
    try:
        rows, _offset = tertiary_progress.read_trace(trace_path, 0)
        with _STATE_LOCK:
            profile = _load_timing_profile()
            share = tertiary_progress.noncached_share(profile, kind, rows) if rows else 0.0
            tertiary_progress.update_profile(
                profile,
                kind,
                trace_rows=rows,
                sample_count=len(sample_kinds),
                nextflow_seconds=nextflow_elapsed,
                postprocessing_seconds=postprocessing_elapsed,
                promote_seconds=promote_elapsed,
                flank_rescue_count=flank_rescue_count,
                flank_rescue_seconds=flank_rescue_elapsed,
                step_observations=pp_progress.step_observations if pp_progress else None,
                sample_step_seconds_seen=pp_progress.sample_seconds if pp_progress else None,
            )
            tertiary_progress.save_profile(_timing_profile_path(), profile)
        _log(f"[progress] timing profile updated for {kind} "
             f"({len(rows)} trace rows, Nextflow work actually run {share:.0%})")
    except Exception as exc:  # noqa: BLE001 — progress learning is best-effort
        _log(f"[progress] warning: timing profile not updated: {exc}")


def _run_prs_postprocessing(samples, job_id):
    """Run to terminal status inside the parent job, retaining sample locks."""
    from ..services import prs, prs_jobs
    from . import prs_run
    children, warnings = {}, []
    owner = str((dragen_jobs.load_state(job_id) or {}).get('requested_by') or '')
    _set_step(job_id, 'post-processing:prs', prs_execution='postprocessing', prs_progress_pct=95)
    for index, sample in enumerate(samples):
        sid = sample['sample_id']
        started = time.monotonic()
        last_phase = None
        def changed(child):
            nonlocal last_phase
            children[sid] = prs_jobs.public_job(child)
            phase = child.get('step', '')
            fraction = 0.05
            if '容器暫存' in phase: fraction = .15
            elif 'gVCF' in phase: fraction = .3
            elif '祖源與品質' in phase: fraction = .75
            if child['status'] not in prs_jobs.ACTIVE: fraction = 1
            fields = dict(prs_jobs=dict(children), prs_sample=sid, prs_phase=phase,
                          prs_progress_pct=95+4*(index+fraction)/len(samples))
            _update(job_id, **fields)
            if (phase, child['status']) != last_phase:
                _log(postprocessing_log.event(sid, 'prs', child['status'], detail=phase))
                last_phase = phase, child['status']
        worker = submitted = None
        _log(postprocessing_log.event(sid, 'prs', 'start', detail='三級後處理'))
        try:
            submitted = prs_jobs.start(sid, username=owner, parent_job_id=job_id, launch=False)
            children[sid] = submitted
            _update(job_id, prs_jobs=dict(children), prs_sample=sid)
            with (prs_jobs.job_dir(submitted['job_id'])/'log.txt').open('a', buffering=1) as log:
                worker = prs_run.Worker(submitted['job_id'], log_stream=log, on_update=changed)
                try:
                    worker.run(sample_locks_held=True)
                except BaseException as exc:
                    cancelled = isinstance(exc, (SystemExit, KeyboardInterrupt, prs_run.Cancelled))
                    traceback.print_exc(file=log)
                    worker.update(status='cancelled' if cancelled else 'failed',
                                  step='已取消' if cancelled else '失敗', error=str(exc))
                    if isinstance(exc, (SystemExit, KeyboardInterrupt)):
                        raise
            child = worker.job
            detail = child.get('error') or child.get('warning') or ''
            if child['status'] != 'done':
                warnings.append(f'PRS {sid} 未完整完成：{detail or child["status"]}；可至個案PRS卡片補跑')
            _log(postprocessing_log.event(sid, 'prs', child['status'], elapsed=time.monotonic()-started, detail=detail))
        except BaseException as exc:
            interrupted = isinstance(exc, (SystemExit, KeyboardInterrupt))
            terminal = 'cancelled' if interrupted else 'failed'
            if worker is not None:
                worker.update(status=terminal, step='已取消' if interrupted else '失敗', error=str(exc))
            elif submitted:
                record = prs_jobs.read_job(submitted['job_id'])
                record.update(status=terminal, step='已取消' if interrupted else '失敗', error=str(exc), updated=time.time())
                prs.atomic_json(prs_jobs.job_dir(submitted['job_id'])/'state.json', record)
                children[sid] = prs_jobs.public_job(record)
                _update(job_id, prs_jobs=dict(children))
            else:
                children[sid] = dict(status='blocked', error=str(exc))
            if interrupted:
                raise
            warnings.append(f'PRS {sid} 未完成：{exc}；可至個案PRS卡片補跑')
            _log(postprocessing_log.event(sid, 'prs', 'failed', elapsed=time.monotonic()-started, detail=str(exc)))
        _update(job_id, prs_jobs=dict(children), prs_progress_pct=95+4*(index+1)/len(samples))
    existing = (dragen_jobs.load_state(job_id) or {}).get('annotation_warnings') or []
    _update(job_id, annotation_warnings=list(dict.fromkeys(existing+warnings)))
    return children


def _add_annotation_warnings(job_id: str, warnings: list[str]) -> None:
    if not warnings:
        return
    existing = (dragen_jobs.load_state(job_id) or {}).get('annotation_warnings') or []
    _update(job_id, annotation_warnings=list(dict.fromkeys(existing + warnings)))


def _flank_rescue_eligible(samples: list[dict], mode: str) -> list[dict]:
    return [s for s in samples if mode == "inhouse" and str(s.get("seq_type")).upper() == "WES"]


def _run_flank_rescue(
    job_id: str,
    *,
    samples: list[dict],
    mode: str,
    staging_root: Path,
    nf_config: Path,
    nf_work: Path,
    nf_launch: Path,
    progress=None,
    expected_seconds: float = 0.0,
) -> dict[str, Path]:
    """Research-only rescue of ClinVar P/LP sites just outside the capture
    target (in-house WES only; see services/flank_rescue.py).

    Best-effort: any failure is a warning and the case is published without
    rescue rows.  Writes ``08/{SID}.flank_rescue.{acmg.tsv,json}`` in the
    staged sample directory and returns ``{SID: rescue raw TSV}``.  Secondary
    output and the case's 00-07 are only read.
    """
    eligible = _flank_rescue_eligible(samples, mode)
    if not eligible:
        return {}
    _set_step(job_id, "flank-rescue", flank_rescue_progress={"done": 0, "total": len(eligible)})
    started = time.monotonic()
    warnings: list[str] = []
    # Job log: three lines per case (start / called / result).  Tool and
    # Nextflow output go to postprocessing.log like the other steps.
    raw_log = TERTIARY_JOBS_DIR / job_id / "postprocessing.log"
    raw_log.parent.mkdir(parents=True, exist_ok=True)
    raw_lock = threading.Lock()

    def tool_log(message: str = "") -> None:
        with raw_lock, raw_log.open("a", encoding="utf-8") as handle:
            handle.write(f"[{_now()}] {message}\n")

    def event(sid: str, status: str, detail: str = "", elapsed: float | None = None) -> None:
        _log(postprocessing_log.event(sid, "flank-rescue", status, elapsed=elapsed, detail=detail))

    try:
        site_manifest = flank_rescue.ensure_sites(log=tool_log)
    except Exception as exc:  # noqa: BLE001 — Research-only extra, never a release gate
        for sample in eligible:
            event(sample["sample_id"], "skipped", f"site list unavailable: {exc}")
        _add_annotation_warnings(job_id, [f"flank rescue未執行：位點清單無法建立（{exc}）"])
        return {}
    sites = flank_rescue.load_sites()
    for sample in eligible:
        event(sample["sample_id"], "start",
              f"{len(sites)} ClinVar P/LP sites ≤{flank_rescue.PAD} bp outside the target "
              f"(ClinVar {site_manifest.get('clinvar_release')}); tool_log={raw_log.name}")
    rescue_root = TERTIARY_JOBS_DIR / job_id / "flank_rescue"
    summaries: dict[str, dict] = {}

    def call(sample: dict) -> tuple[str, dict]:
        source_sid = sample["source_sample_id"]
        input_dir = _pipeline_input_dir(Path(sample["vcf_path"]), mode)
        return sample["sample_id"], flank_rescue.call_sample(
            source_sample_id=source_sid, input_dir=input_dir,
            out_dir=rescue_root / flank_rescue.pseudo_id(source_sid), sites=sites, log=tool_log,
        )

    workers = max(1, min(len(eligible), (os.cpu_count() or 2) // max(1, flank_rescue.threads()), 4))
    tracker = tertiary_progress.FlankRescueProgress(
        total=len(eligible), expected_seconds=expected_seconds or 60.0 * len(eligible), workers=workers,
    )

    def publish(**extra) -> None:
        if progress is None:
            return
        try:
            progress(tracker.fraction(), **extra)
        except Exception:  # noqa: BLE001 — progress must never break the job
            pass

    from concurrent.futures import ThreadPoolExecutor, as_completed
    with tertiary_progress.Ticker(publish), ThreadPoolExecutor(max_workers=workers) as pool:
        futures = {pool.submit(call, sample): sample for sample in eligible}
        for future in as_completed(futures):
            sample = futures[future]
            try:
                sid, summary = future.result()
                summaries[sid] = summary
                event(sid, "info", flank_rescue.describe(summary))
            except Exception as exc:  # noqa: BLE001
                event(sample["sample_id"], "failed", f"calling: {str(exc).splitlines()[0][:500]}")
                warnings.append(f"flank rescue {sample['sample_id']} 失敗：{str(exc).splitlines()[0]}")
            tracker.case_done()
            publish(flank_rescue_progress={"done": tracker.done, "total": tracker.total})
    called = [sample for sample in eligible if (summaries.get(sample["sample_id"]) or {}).get("called")]
    nextflow_status = "not_needed"
    annotation_seconds = 0.0
    if called:
        tracker.start_annotation()
        publish(flank_rescue_progress={"done": tracker.total, "total": tracker.total, "annotating": True})
        sheet = TERTIARY_JOBS_DIR / job_id / "flank_rescue_samplesheet.csv"
        with sheet.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=["sample_id", "pipeline_type", "input_dir", "seq_type", "hpo"])
            writer.writeheader()
            for sample in called:
                pseudo = flank_rescue.pseudo_id(sample["source_sample_id"])
                writer.writerow({"sample_id": pseudo, "pipeline_type": "nckuh",
                                 "input_dir": str(rescue_root / pseudo), "seq_type": "WES", "hpo": ""})
        command = [
            "nextflow", "-c", str(nf_config), "run", str(config.TERTIARY_CODE_DIR / "main_tertiary.nf"),
            "-profile", config.TERTIARY_PROFILE, "-work-dir", str(nf_work),
            "--pipeline_type", "nckuh", "--samplesheet", str(sheet), "--out_dir", str(staging_root),
            "--run_pgx", "false", "--academic_dbnsfp", "true",
            "-ansi-log", "false", "-resume",
        ]
        run_cmd = tertiary_workspace.nextflow_command(
            command, _nf_work_root(), "nckuh", job_id, config.TERTIARY_ENV_SCRIPT,
            sys.executable, REPO_ROOT / "backend",
        )
        lock = _acquire_nextflow_cache_lock(mode)
        annotation_started = time.monotonic()
        try:
            _run(run_cmd, label="flank rescue: tertiary annotation", cwd=nf_launch,
                 raw_log=raw_log, quiet=True)
            nextflow_status = "done"
        except Exception as exc:  # noqa: BLE001
            nextflow_status = "failed"
            warnings.append(f"flank rescue的三級註解失敗：{exc}")
        finally:
            _release_nextflow_cache_lock(lock)
        annotation_seconds = time.monotonic() - annotation_started
    results: dict[str, Path] = {}
    for sample in eligible:
        sid, source_sid = sample["sample_id"], sample["source_sample_id"]
        summary = summaries.get(sid)
        if summary is None:
            continue
        pseudo = flank_rescue.pseudo_id(source_sid)
        post_dir = staging_root / source_sid / sample_layout.POSTPROCESSING_DIRNAME
        post_dir.mkdir(parents=True, exist_ok=True)
        staged_tsv = staging_root / pseudo / "03_acmg" / f"{pseudo}.snv_indel.acmg.tsv"
        status = "no_variant"
        if summary.get("called"):
            if nextflow_status == "done" and staged_tsv.is_file():
                target = post_dir / f"{sid}.flank_rescue.acmg.tsv"
                shutil.copyfile(staged_tsv, target)
                results[sid] = target
                status = "annotated"
            else:
                status = "annotation_failed"
                if nextflow_status == "done":
                    warnings.append(f"flank rescue {sid}：三級沒有產生註解結果")
        shutil.rmtree(staging_root / pseudo, ignore_errors=True)
        record = {**summary, "status": status, "job_id": job_id,
                  "site_list": {k: site_manifest.get(k) for k in
                                ("clinvar_release", "clinvar_vcf", "target_bed", "target_bed_md5", "pad", "window", "counts")}}
        record.pop("vcf", None)
        (post_dir / f"{sid}.flank_rescue.json").write_text(
            json.dumps(record, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        detail = {"annotated": f"{summary.get('called')} site(s) annotated in {annotation_seconds:.0f}s",
                  "no_variant": "no ClinVar P/LP site called",
                  "annotation_failed": "tertiary annotation failed (see tool_log)"}[status]
        event(sid, status, detail, elapsed=time.monotonic() - started)
    shutil.rmtree(rescue_root, ignore_errors=True)
    tracker.finish()
    publish(flank_rescue_progress={"done": tracker.total, "total": tracker.total})
    _update(job_id, flank_rescue={sid: {k: summaries[sid].get(k) for k in ("called", "sites_tested", "seconds")}
                                    for sid in summaries})
    _add_annotation_warnings(job_id, warnings)
    return results


CANCEL_POLL_SECONDS = 2.0


def _start_cancel_watch(job_id: str) -> threading.Thread:
    """Terminate this job when another host asks (dragen_jobs.cancel_job).

    That host cannot signal our processes; it writes ``cancel.request`` in the
    shared job directory.  We then SIGTERM our own process group, exactly what
    a cancel on this host does (Nextflow and tools stop, the main thread runs
    the normal cancellation cleanup).
    """
    request = dragen_jobs.cancel_request_path(job_id)

    def watch() -> None:
        while True:
            time.sleep(CANCEL_POLL_SECONDS)
            try:
                found = request.is_file()
            except OSError:
                continue
            if found:
                _log(f"[tertiary_run] cancel requested from another host ({request.name})")
                try:
                    # The worker leads its own session (start_new_session);
                    # never signal a group it does not lead.
                    if os.getpgid(0) == os.getpid():
                        os.killpg(os.getpid(), signal.SIGTERM)
                    else:
                        os.kill(os.getpid(), signal.SIGTERM)
                except OSError:
                    pass
                return

    thread = threading.Thread(target=watch, name="tertiary-cancel-watch", daemon=True)
    thread.start()
    return thread


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--job-id", required=True)
    ap.add_argument("--vcf",    default="")
    ap.add_argument("--sample", default="")
    ap.add_argument("--source-sample", default="")
    ap.add_argument("--batch-json", default="")
    ap.add_argument("--mode",   default="dragen", choices=["dragen", "inhouse"])
    ap.add_argument(
        "--research-only", "--with-extra-vep",
        dest="research_only", action="store_true",
    )
    ap.add_argument("--without-pgx", action="store_true")
    ap.add_argument("--with-prs", action="store_true")
    # Retained in job metadata only; pipeline v3.2 04_mito output is copied.
    ap.add_argument("--mito-vcf", default="")
    args = ap.parse_args()

    _load_secrets()
    # Console-script shebangs use env python3. Keep them on the same Python
    # environment as the web/worker (Polars and other installed dependencies).
    os.environ['PATH'] = str(Path(sys.executable).parent) + os.pathsep + os.environ.get('PATH', '')
    os.environ['NGS_UI_PYTHON_BIN'] = sys.executable
    _log(f'[runtime] Python={sys.executable}; Research-only={bool(args.research_only)}')

    job_id = args.job_id
    samples = _load_samples(args)
    mode = samples[0]["mode"]
    sample_ids = [sample["sample_id"] for sample in samples]

    scripts = REPO_ROOT / "scripts"
    pipeline_type = "dragen" if mode == "dragen" else "nckuh"
    work_lease = nextflow_work.acquire_lease(_nf_work_root(), pipeline_type)
    os.environ.update(nextflow_work.lease_env(_nf_work_root(), pipeline_type, work_lease))
    nf_launch, nf_work = _nextflow_context(samples)
    lock_handles: list[object] = []
    nextflow_cache_lock: object | None = None
    pp_ticker: tertiary_progress.Ticker | None = None
    staging_root: Path | None = None
    publication_root: Path | None = None
    rollback_root: Path | None = None
    runtime_job: Path | None = None
    previous_environment: dict[str, str | None] = {}
    job_succeeded = False
    seeded_resume_session: str | None = None
    previous_main_sigterm = signal.getsignal(signal.SIGTERM)

    def cleanup_on_sigterm(_signum, _frame):
        raise SystemExit(143)

    signal.signal(signal.SIGTERM, cleanup_on_sigterm)
    _start_cancel_watch(job_id)

    started_at = _now()
    job_started = time.monotonic()
    timing_profile = _load_timing_profile()
    sample_kinds = [
        tertiary_progress.kind_key(pipeline_type, sample["seq_type"]) for sample in samples
    ]
    flank_rescue_kinds = [
        tertiary_progress.kind_key(pipeline_type, sample["seq_type"])
        for sample in (_flank_rescue_eligible(samples, mode) if args.research_only else [])
    ]
    progress_bands = tertiary_progress.phase_bands(
        timing_profile, sample_kinds, with_prs=bool(args.with_prs),
        flank_rescue_kinds=flank_rescue_kinds,
    )
    nextflow_elapsed: float | None = None
    flank_rescue_count = 0
    flank_rescue_elapsed: float | None = None
    postprocessing_elapsed: float | None = None

    # ETA baseline: (monotonic time, pct) where real work started. Cached
    # Nextflow tasks move it, so a resumed run's instant jump is not speed.
    eta_baseline = [job_started, 0.0]

    def set_progress(phase: str, fraction: float, *, rebase_eta: bool = False, **extra) -> None:
        pct = tertiary_progress.band_pct(progress_bands, phase, fraction)
        if rebase_eta:
            eta_baseline[:] = [time.monotonic(), pct]
        _update(
            job_id,
            progress_pct=pct,
            progress_phase=phase,
            progress_eta_seconds=tertiary_progress.eta_seconds(
                eta_baseline[0], pct, base_pct=eta_baseline[1],
            ),
            **extra,
        )

    _set_step(
        job_id, "detect-pipeline-output", state="running", started_at=started_at,
        progress_pct=0.0, progress_phase="pre",
        progress_bands={k: list(v) for k, v in progress_bands.items()},
    )
    try:
        lock_handles = _acquire_sample_locks(
            sample_ids + [sample["source_sample_id"] for sample in samples]
        )
        staging_root, publication_root, rollback_root = _prepare_job_staging(job_id, pipeline_type)
        runtime_job = staging_root.parent
        runtime_env = tertiary_workspace.environment(_nf_work_root(), pipeline_type, job_id)
        previous_environment = {key: os.environ.get(key) for key in runtime_env}
        os.environ.update(runtime_env)
        nf_config = tertiary_workspace.nextflow_config(
            TERTIARY_NEXTFLOW_CONFIG, _nf_work_root(), pipeline_type, job_id,
            config.TERTIARY_PROFILE,
        )
        _log(f'[pipeline] host={config.HOST_ROLE}; code={config.TERTIARY_CODE_DIR}; '
             f'config={TERTIARY_NEXTFLOW_CONFIG}; profile={config.TERTIARY_PROFILE}')
        _log(f'[workspace] staging={staging_root}; tmp={runtime_env["TMPDIR"]}; publication={publication_root}')
        nf_launch.mkdir(parents=True, exist_ok=True)
        nf_work.mkdir(parents=True, exist_ok=True)
        _update(
            job_id,
            staging_root=str(staging_root),
            publication_staging_root=str(publication_root),
            temporary_dir=runtime_env['TMPDIR'],
            nextflow_launch_dir=str(nf_launch),
            nextflow_work_dir=str(nf_work),
            nextflow_cache_scope=pipeline_type,
        )

        # Existing live output is recorded for operator context only.
        # It never decides whether Nextflow runs; dependency/cache decisions
        # belong to Nextflow -resume.
        existing_by_sid: dict[str, dict[str, Path]] = {}
        pending_samples: list[dict] = list(samples)
        rescue_raw_by_sid: dict[str, Path] = {}
        for sample in samples:
            sid = sample["sample_id"]
            source_sid = sample["source_sample_id"]
            outputs, missing, found_under = _pipeline_outputs_for(
                sid,
                source_sid,
                require_pgx=not args.without_pgx,
                require_str=True,
            )
            present = ", ".join(sorted(outputs)) or "none"
            status = "complete" if not missing else f"missing {', '.join(missing)}"
            _log(
                f"[detect] {sid}: live output {status} under "
                f"{PIPELINE_OUT_ROOT / (found_under or sid)} "
                f"(present: {present}); Nextflow -resume will run"
            )

        if pending_samples:
            _log(f"[detect] running nextflow for {len(pending_samples)} sample(s)")

            if pending_samples:
                # 2. v3.x pipeline input. The official pipeline owns
                # PREPARE_VCF / PREPARE_VCF_DRAGEN; NGS-UI only writes the
                # multi-row sample sheet.
                _set_step(job_id, "samplesheet")
                samplesheet = _write_samplesheet(
                    job_id,
                    samples=pending_samples,
                )
                _log(f"[samplesheet] {samplesheet}")
                for sample in pending_samples:
                    _log(
                        "[samplesheet] "
                        f"source_sample_id={sample['source_sample_id']} "
                        f"ui_sample_id={sample['sample_id']} "
                        f"pipeline_type={pipeline_type} "
                        f"input_dir={_pipeline_input_dir(Path(sample['vcf_path']), mode)}"
                    )

                # 3. Nextflow → job-private staging/<source SID>/...
                _set_step(job_id, "waiting-nextflow-cache")
                nf_progress = tertiary_progress.NextflowProgress(
                    kinds=[
                        tertiary_progress.kind_key(pipeline_type, sample["seq_type"])
                        for sample in pending_samples
                    ],
                    profile=timing_profile,
                    with_pgx=not args.without_pgx,
                )
                trace_path = TERTIARY_JOBS_DIR / job_id / "trace.txt"

                def emit_nextflow_events(events: list[dict]) -> None:
                    for item in events:
                        process = item["process"]
                        slug = process.lower().replace("_", "-")
                        if item["event"] == "start":
                            _log(f"[nextflow-step] {process} start")
                            _record_nextflow_step(job_id, slug, process, "start")
                        else:
                            elapsed = item.get("elapsed")
                            _log(
                                f"[nextflow-step] {process} done "
                                f"{item.get('done')}/{item.get('total')} "
                                f"elapsed={(elapsed or 0) / 60:.1f}m"
                            )
                            _record_nextflow_step(
                                job_id, slug, process, "done",
                                elapsed=elapsed, done=item.get("done"), total=item.get("total"),
                            )

                def publish_nextflow_progress() -> None:
                    emit_nextflow_events(nf_progress.poll_trace(trace_path))
                    set_progress(
                        "nextflow",
                        nf_progress.fraction(),
                        nextflow_current=nf_progress.current(),
                        nextflow_processes=nf_progress.snapshot(),
                    )

                def track_nextflow(line: str) -> None:
                    parsed = tertiary_progress.parse_stdout_task(line)
                    if parsed is None:
                        return
                    emit_nextflow_events(nf_progress.on_stdout(line))
                    # Every submitted/cached task updates the live block.
                    set_progress(
                        "nextflow",
                        nf_progress.fraction(),
                        rebase_eta=parsed[1] == "cached",
                        nextflow_current=nf_progress.current(),
                        nextflow_processes=nf_progress.snapshot(),
                    )

                _log(
                    f"[nextflow] waiting for shared {pipeline_type} cache lineage"
                )
                nextflow_cache_lock = _acquire_nextflow_cache_lock(mode)
                _log(f"[nextflow] acquired shared {pipeline_type} cache lock")
                seeded_context = _seed_shared_nextflow_context(
                    samples,
                    launch_dir=nf_launch,
                )
                if seeded_context is not None:
                    seeded_resume_session, nf_work = seeded_context
                    _write_shared_work_pointer(nf_launch, nf_work)
                else:
                    # A job may have waited while another worker initialized
                    # this lineage. Re-read its persisted work root after the
                    # mode lock is acquired instead of using the stale path
                    # calculated before the wait.
                    _same_launch, nf_work = _nextflow_context(samples)
                    nf_work.mkdir(parents=True, exist_ok=True)
                    _write_shared_work_pointer(nf_launch, nf_work)
                _update(
                    job_id,
                    shared_resume_session=seeded_resume_session,
                    nextflow_work_dir=str(nf_work),
                )
                if seeded_resume_session:
                    _log(
                        "[nextflow] adopted previous cache session "
                        f"{seeded_resume_session} into shared {pipeline_type} lineage"
                    )
                _set_step(job_id, "nextflow")
                set_progress("nextflow", 0.0)

                samplesheet = TERTIARY_JOBS_DIR / job_id / "samplesheet.csv"
                nextflow_cmd = [
                    "nextflow",
                    "-c", str(nf_config),
                    "run", str(config.TERTIARY_CODE_DIR / "main_tertiary.nf"),
                    "-profile", config.TERTIARY_PROFILE,
                    "-work-dir", str(nf_work),
                    "--pipeline_type", pipeline_type,
                    "--samplesheet", str(samplesheet),
                    "--out_dir", str(staging_root),
                ]
                if args.without_pgx:
                    nextflow_cmd += ["--run_pgx", "false"]
                if args.research_only:
                    nextflow_cmd += ["--academic_dbnsfp", "true"]
                # Plain task lines (full process names) + a trace file drive
                # the progress bar; neither option affects -resume task hashes.
                nextflow_cmd += ["-ansi-log", "false", "-with-trace", str(trace_path)]
                nextflow_cmd.append("-resume")
                if seeded_resume_session:
                    nextflow_cmd.append(seeded_resume_session)
                nextflow_run_label = "2b/4 nextflow v3.x"

                nextflow_run_cmd = tertiary_workspace.nextflow_command(
                    nextflow_cmd, _nf_work_root(), pipeline_type, job_id,
                    config.TERTIARY_ENV_SCRIPT,
                    sys.executable, REPO_ROOT / 'backend',
                )

                previous_nextflow_log_signature = (
                    dragen_jobs.nextflow_log_signature(nf_launch)
                )
                nextflow_started = time.monotonic()
                try:
                    with tertiary_progress.Ticker(publish_nextflow_progress):
                        _run(
                            nextflow_run_cmd,
                            label=nextflow_run_label,
                            on_line=track_nextflow,
                            cwd=nf_launch,
                        )
                    nextflow_elapsed = time.monotonic() - nextflow_started
                    emit_nextflow_events(nf_progress.poll_trace(trace_path))
                    emit_nextflow_events(nf_progress.finish_events())
                    set_progress("nextflow", 1.0, nextflow_processes=nf_progress.snapshot(finished=True))
                finally:
                    try:
                        snapshot = dragen_jobs.snapshot_nextflow_log(
                            job_id,
                            nf_launch,
                            previous_nextflow_log_signature,
                        )
                        if snapshot is not None:
                            _log(f"[nextflow] saved run log: {snapshot}")
                        else:
                            _log(
                                "[nextflow] warning: .nextflow.log was not "
                                "available for this run"
                            )
                    except OSError as exc:
                        _log(
                            "[nextflow] warning: failed to save .nextflow.log: "
                            f"{exc}"
                        )
                    finally:
                        _release_nextflow_cache_lock(nextflow_cache_lock)
                        nextflow_cache_lock = None

                for sample in pending_samples:
                    sid = sample["sample_id"]
                    source_sid = sample["source_sample_id"]
                    outputs = _validate_staged_sample(
                        staging_root,
                        source_sid,
                        require_pgx=not args.without_pgx,
                    )
                    existing_by_sid[sid] = outputs
                if args.research_only:
                    flank_rescue_count = len(_flank_rescue_eligible(pending_samples, mode))
                    flank_rescue_started = time.monotonic()
                    rescue_raw_by_sid = _run_flank_rescue(
                        job_id, samples=pending_samples, mode=mode, staging_root=staging_root,
                        nf_config=nf_config, nf_work=nf_work, nf_launch=nf_launch,
                        progress=(lambda fraction, **extra: set_progress("flank_rescue", fraction, **extra))
                        if "flank_rescue" in progress_bands else None,
                        expected_seconds=tertiary_progress.estimate_phase_seconds(
                            timing_profile, "flank_rescue",
                            [tertiary_progress.kind_key(pipeline_type, s["seq_type"])
                             for s in _flank_rescue_eligible(pending_samples, mode)],
                        ),
                    )
                    if flank_rescue_count:
                        flank_rescue_elapsed = time.monotonic() - flank_rescue_started
        # 4. Prepare job-private 08_postprocessing beside staged 00-07.
        _set_step(job_id, "prepare-postprocessing")
        postprocessing_started = time.monotonic()
        set_progress("postprocessing", 0.0)
        pipeline_cnv_by_sid: dict[str, Path] = {}
        raw_tsv_by_sid: dict[str, Path] = {}
        staged_sample_dir_by_sid: dict[str, Path] = {}
        final_raw_tsv_by_sid: dict[str, Path] = {}
        specialized_precomputed = _precompute_specialized(
            {
                sample["sample_id"]: dict(
                    mode=mode,
                    source_vcf=sample["vcf_path"],
                    source_sample_id=sample["source_sample_id"],
                    sample_id=sample["sample_id"],
                    post_dir=staging_root / sample["source_sample_id"] / sample_layout.POSTPROCESSING_DIRNAME,
                    raw_tsv=(existing_by_sid.get(sample["sample_id"]) or {})["snv_indel.acmg.tsv"],
                )
                for sample in samples
                if (existing_by_sid.get(sample["sample_id"]) or {}).get("snv_indel.acmg.tsv") is not None
            },
            parallel_tsv.default_workers(),
        )
        for sample in samples:
            sid = sample["sample_id"]
            prepare_started = time.monotonic()
            _log(postprocessing_log.event(sid, 'prepare', 'start'))
            source_sid = sample["source_sample_id"]
            source_vcf = sample["vcf_path"]
            staged_pipeline_id = source_sid
            staged_sample_dir = staging_root / staged_pipeline_id
            staged_sample_dir_by_sid[sid] = staged_sample_dir
            post_dir = staged_sample_dir / sample_layout.POSTPROCESSING_DIRNAME
            post_dir.mkdir(parents=True, exist_ok=True)
            outputs = existing_by_sid.get(sid) or {}
            existing = outputs.get("snv_indel.acmg.tsv")
            if existing is None:
                raise RuntimeError(f"internal error: no pipeline TSV for {sid}")
            _validate_acmg_tsv(
                existing,
                strict_v31=True,
                expect_academic_dbnsfp=args.research_only,
            )
            sidecar = _ensure_pipeline_annotation_versions(existing)
            _log(f"[source] {sid}: ClinVar baseline metadata {sidecar}")
            raw_tsv_by_sid[sid] = existing
            final_raw_tsv = (
                sample_layout.unified_sample_dir(sid)
                / existing.relative_to(staged_sample_dir)
            )
            final_raw_tsv_by_sid[sid] = final_raw_tsv
            _track_pipeline_source(
                sid,
                post_dir,
                existing,
                source_sample_id=source_sid,
                source_vcf_path=source_vcf,
                pipeline_type=mode,
                published_source=final_raw_tsv,
                seq_type=sample["seq_type"],
                research_only=bool(args.research_only), job_id=job_id,
            )
            _log(f"[source] {sid}: staged immutable SNV TSV {existing}")
            specialized_result = specialized_precomputed.get(sid)
            if specialized_result is None:
                specialized_result = specialized.prepare_outputs(
                    mode=mode, source_vcf=source_vcf, source_sample_id=source_sid,
                    sample_id=sid, post_dir=post_dir, raw_tsv=existing,
                )
            specialized_warnings = list(dict.fromkeys(
                w for loc in specialized_result.get("loci", {}).values() for w in loc.get("warnings", [])
            ))
            specialized_line = (
                f"[specialized] {sid}: {specialized_result['status']}; "
                f"alleles={len(specialized_result['variants'])}"
            )
            if specialized_result["status"] == "not_available" and len(specialized_warnings) <= 1:
                # In-house sources never ship the DRAGEN specialized JSON;
                # one line instead of one identical warning per locus.
                _log(specialized_line + (f" ({specialized_warnings[0]})" if specialized_warnings else ""))
            else:
                _log(specialized_line)
                for warning in specialized_warnings:
                    _log(f"[specialized] {sid}: {warning}")
            ploidy_copy, ploidy_qc_copy = _copy_ploidy_artifacts(
                mode=mode,
                source_vcf=source_vcf,
                source_sample_id=source_sid,
                sample_id=sid,
                post_dir=post_dir,
            )
            if ploidy_copy is None:
                _log(f"[copy] {sid}: matching {mode} ploidy VCF not found for {source_vcf}")
            else:
                ploidy_src, ploidy_dst = ploidy_copy
                _log(f"[copy] {sid}: {ploidy_src} → {ploidy_dst}")
            if ploidy_qc_copy is not None:
                ploidy_qc_src, ploidy_qc_dst = ploidy_qc_copy
                _log(f"[copy] {sid}: future-use ploidy QC {ploidy_qc_src} → {ploidy_qc_dst}")
            automap_work = post_dir / f".roh-automap-{job_id}"
            try:
                roh_summary = roh.prepare_roh_outputs(
                    mode=mode,
                    source_vcf=source_vcf,
                    source_sample_id=source_sid,
                    sample_id=sid,
                    post_dir=post_dir,
                    research_only=bool(args.research_only),
                    automap_runner=(
                        lambda hc_vcf, automap_sid: _run_automap_for_roh(
                            hc_vcf,
                            automap_sid,
                            post_dir=post_dir,
                            job_id=job_id,
                        )
                        if mode == "inhouse" and args.research_only
                        else None
                    ),
                )
            finally:
                shutil.rmtree(automap_work, ignore_errors=True)
            _log(
                f"[roh] {sid}: source={roh_summary.get('source')} "
                f"regions={roh_summary.get('region_count_default')}/"
                f"{roh_summary.get('region_count_all')} "
                f"reason={roh_summary.get('selection_reason')}"
            )
            for warning in roh_summary.get("warnings") or []:
                _log(f"[roh] {sid}: warning: {warning}")
            mito_src = outputs.get("mito.tsv")
            if mito_src is None:
                _log(
                    f"[copy] {sid}: mito output not found under staged "
                    f"{staged_sample_dir}/04_mito/"
                )
            else:
                mito_dst = sample_layout.scoped_file(
                    post_dir,
                    sid,
                    "mito.annotated.tsv",
                    for_write=True,
                    force_prefixed=True,
                )
                shutil.copyfile(mito_src, mito_dst)
                try:
                    mito_changed = mitomap_mito.annotate_mito_tsv(mito_dst)
                except Exception:
                    mito_changed = False
                if mito_changed:
                    _log(f"[derived] {sid}: MITOMAP-enriched mito TSV → {mito_dst}")
                else:
                    mito_dst.unlink(missing_ok=True)
                    _log(f"[source] {sid}: use pipeline mito TSV directly ({mito_src})")
            str_src = outputs.get("str.tsv")
            if str_src is None:
                _log(
                    f"[copy] {sid}: STR output not found under staged "
                    f"{staged_sample_dir}/05_str/"
                )
            else:
                _log(f"[source] {sid}: use pipeline STR TSV directly ({str_src})")
            pgx_files = _find_pipeline_pgx_files(
                staged_pipeline_id,
                root=staging_root,
            )
            if not pgx_files and not args.without_pgx:
                _log(
                    f"[copy] {sid}: PGx outputs not found under staged "
                    f"{staged_sample_dir}/07_pgx/"
                )
            for dst_name, pgx_src in sorted(pgx_files.items()):
                _log(f"[source] {sid}: use pipeline {dst_name} directly ({pgx_src})")
            for kind in ("cnv", "sv"):
                key = f"{kind}.annotated.tsv"
                annotsv_src = outputs.get(key)
                if annotsv_src is None:
                    _log(
                        f"[copy] {sid}: {kind.upper()} AnnotSV output not found "
                        f"under staged {staged_sample_dir}/06_cnv_sv/"
                    )
                    continue
                if kind == "cnv":
                    pipeline_cnv_by_sid[sid] = annotsv_src
                _log(f"[source] {sid}: use pipeline {kind.upper()} TSV directly ({annotsv_src})")
            _log(postprocessing_log.event(sid, 'prepare', 'done', elapsed=time.monotonic()-prepare_started))

        # 5. Post-processing chain, step by step for chunks of samples: each
        # resource (GeneBe, SpliceAI/VEP, in-house AF, ClinVar, LitVar2, GIAB,
        # MANE, GPN) is queried once per chunk instead of once per sample.
        # ClinVar is compared against the weekly UI snapshot; the fixed
        # pipeline annotation remains immutable.
        _set_step(job_id, "post-processing")
        post_chunks = _postprocessing_chunks(samples, raw_tsv_by_sid)
        pp_progress = tertiary_progress.PostprocessingProgress(
            chunks=[
                [tertiary_progress.kind_key(pipeline_type, s["seq_type"]) for s in chunk]
                for chunk in post_chunks
            ],
            profile=timing_profile,
            research_only=bool(args.research_only),
            dragen=(mode == "dragen"),
            workers=parallel_tsv.default_workers(),
        )

        def publish_postprocessing_progress() -> None:
            set_progress("postprocessing", pp_progress.fraction())

        def track_post_processing(line: str, sample: str | None = None) -> None:
            match = _POSTPROC_MARKER_RE.search(line)
            if not match:
                return
            group_tag, step, marker, marker_sample, elapsed = match.groups()
            marker_sample = marker_sample or sample
            pp_progress.on_marker(
                step, marker, float(elapsed) if elapsed else None, sample=marker_sample,
            )
            if marker == "start":
                group = "post-processing" if group_tag == "post-processing-step" else "sample-step"
                _set_step(job_id, f"{group}:{step}", log_transition=False)
            publish_postprocessing_progress()

        post_processing_count = len(samples)
        post_log = TERTIARY_JOBS_DIR / job_id / "postprocessing.log"
        pp_ticker = tertiary_progress.Ticker(publish_postprocessing_progress).start()
        done_before_chunk = 0
        for chunk_index, chunk in enumerate(post_chunks):
            pp_progress.start_chunk(chunk_index)
            chunk_ids = [sample["sample_id"] for sample in chunk]
            _update(
                job_id,
                post_processing_sample_index=done_before_chunk,
                post_processing_sample_count=post_processing_count,
                post_processing_sample_id=",".join(chunk_ids),
                post_processing_chunk_index=chunk_index,
                post_processing_chunk_count=len(post_chunks),
                # Backward-compatible keys for older frontends/state readers.
                stopgap_sample_index=done_before_chunk,
                stopgap_sample_count=post_processing_count,
                stopgap_sample_id=",".join(chunk_ids),
            )
            entries = []
            work_tsvs: list[Path] = []
            for sample in chunk:
                sid = sample["sample_id"]
                post_dir = staged_sample_dir_by_sid[sid] / sample_layout.POSTPROCESSING_DIRNAME
                for pattern in (".snv_indel.*.working.tsv", ".flank_rescue.*.working.tsv"):
                    for stale_work in post_dir.glob(pattern):
                        stale_work.unlink(missing_ok=True)
                work_tsv = post_dir / f".snv_indel.{job_id}.working.tsv"
                work_tsvs.append(work_tsv)
                entries.append({
                    "sample": sid,
                    "work_tsv": str(work_tsv),
                    "raw_tsv": str(raw_tsv_by_sid[sid]),
                    "post_dir": str(post_dir),
                    "seq_type": sample["seq_type"],
                })
                rescue_raw = rescue_raw_by_sid.get(sid)
                if rescue_raw is not None:
                    # Annotated with the case, saved as {SID}.flank_rescue.annotated.tsv
                    # and merged into the review TSV (postprocess_batch.py).
                    rescue_work = post_dir / f".flank_rescue.{job_id}.working.tsv"
                    work_tsvs.append(rescue_work)
                    entries.append({
                        "sample": f"{sid}.flank_rescue",
                        "work_tsv": str(rescue_work),
                        "raw_tsv": str(rescue_raw),
                        "post_dir": str(post_dir),
                        "seq_type": sample["seq_type"],
                        "rescue_of": sid,
                    })
            previous_sigterm = signal.getsignal(signal.SIGTERM)

            def cleanup_work_on_sigterm(_signum, _frame, work_tsvs=work_tsvs):
                for path in work_tsvs:
                    path.unlink(missing_ok=True)
                raise SystemExit(143)

            signal.signal(signal.SIGTERM, cleanup_work_on_sigterm)
            chunk_manifest = TERTIARY_JOBS_DIR / job_id / f"postprocessing-chunk-{chunk_index + 1}.json"
            try:
                for entry in entries:
                    shutil.copyfile(entry["raw_tsv"], entry["work_tsv"])
                chunk_manifest.write_text(
                    json.dumps({"samples": entries}, ensure_ascii=False, indent=2),
                    encoding="utf-8",
                )
                post_args = [sys.executable, str(scripts / "postprocess_batch.py"),
                             "--manifest", str(chunk_manifest), "--raw-log", str(post_log)]
                post_args.append("--research-only" if args.research_only else "--skip-spliceai")
                label = (
                    f"batch {chunk_index + 1}/{len(post_chunks)} ({len(chunk)} samples)"
                    if len(chunk) > 1 or len(post_chunks) > 1 else chunk_ids[0]
                )
                _log(f"[post-processing] chunk {chunk_index + 1}/{len(post_chunks)}: {', '.join(chunk_ids)}")
                _run(
                    post_args,
                    label=f"post-processing {label}",
                    on_line=track_post_processing,
                    display_cmd=["post-processing", "--manifest", str(chunk_manifest),
                                 *post_args[-1:]],
                    post_sample=label, raw_log=post_log,
                )
                for sample in chunk:
                    sid = sample["sample_id"]
                    staged_sample_dir = staged_sample_dir_by_sid[sid]
                    post_dir = staged_sample_dir / sample_layout.POSTPROCESSING_DIRNAME
                    _record_gpn_completion(job_id, sid, post_dir, bool(args.research_only))
                    _run_cnv_rescue_for_sample(
                        mode=mode, sample=sample, base_tsv=pipeline_cnv_by_sid[sid],
                        post_dir=post_dir, scripts=scripts, job_id=job_id,
                        # cnv-rescue runs per sample; tag its markers for progress.
                        on_line=lambda line, sid=sid: track_post_processing(line, sample=sid),
                    )
                    sample_layout.write_layout_marker_in_sample_dir(
                        staged_sample_dir,
                        sid,
                        source_id=sample["source_sample_id"],
                        raw_tsv=raw_tsv_by_sid[sid],
                    )
            finally:
                for path in work_tsvs:
                    path.unlink(missing_ok=True)
                signal.signal(signal.SIGTERM, previous_sigterm)
            pp_progress.finish_chunk(chunk_index)
            done_before_chunk += len(chunk)
            publish_postprocessing_progress()

        pp_ticker.stop()
        pp_ticker = None
        postprocessing_elapsed = time.monotonic() - postprocessing_started
        set_progress("postprocessing", 1.0)

        # 6. Promote every fully prepared generation. Keep every backup until
        # the whole batch has switched so a later sample failure can roll back
        # earlier samples from the same job.
        _set_step(job_id, "promote-output")
        set_progress("promote", 0.0)
        promote_started = time.monotonic()
        promote_units = max(1, 2 * len(samples))  # copy + activate per sample
        promote_done = 0
        publication_samples: dict[str, Path] = {}
        # Transfer and verify the entire batch before replacing any live data.
        for sample in samples:
            sid = sample['sample_id']
            source = staged_sample_dir_by_sid[sid]
            destination = publication_root / sid
            stats = tertiary_workspace.verified_copytree(source, destination)
            _rebase_staged_derived_paths(
                sample_id=sid,
                stage_post_dir=destination / sample_layout.POSTPROCESSING_DIRNAME,
                final_raw_tsv=final_raw_tsv_by_sid[sid],
                final_post_dir=sample_layout.unified_postprocessing_dir(sid),
                source_sample_dir=source,
            )
            publication_samples[sid] = destination
            _log(f'[publish-copy] {sid}: verified {stats["files"]} files, {stats["bytes"]} bytes')
            promote_done += 1
            set_progress("promote", promote_done / promote_units)
        promoted_batches: list[list[tuple[Path | None, Path, Path]]] = []
        try:
            for sample in samples:
                sid = sample["sample_id"]
                operations = _promote_staged_generation(
                    sample_id=sid,
                    staged_sample_dir=publication_samples[sid],
                    live_sample_dir=sample_layout.unified_sample_dir(sid),
                    rollback_sample_dir=rollback_root / sid,
                )
                promoted_batches.append(operations)
                live_post = sample_layout.unified_postprocessing_dir(sid)
                for stale_work in live_post.glob(".snv_indel.*.working.tsv"):
                    stale_work.unlink(missing_ok=True)
                _log(f"[promote] {sid}: staged generation activated")
                promote_done += 1
                set_progress("promote", promote_done / promote_units)
        except BaseException:
            rollback_errors = []
            for operations in reversed(promoted_batches):
                try:
                    _rollback_promotion_operations(operations)
                except RuntimeError as error:
                    rollback_errors.append(str(error))
            if rollback_errors:
                _log('[rollback] ' + '; '.join(rollback_errors))
            raise

        from ..services import sample_loader
        for sid in sample_ids:
            try:
                sample_loader.invalidate_sample_cache(
                    sample_layout.unified_postprocessing_dir(sid)
                )
                sample_loader.update_case_table_row(sid)
            except Exception as cache_error:
                _log(f"[cache] {sid}: refresh failed: {cache_error}")
        # WES recurrence table for the ACMG rule engine (plan §5.2): add or
        # replace each published WES case; non-WES/test samples are skipped.
        try:
            from ..services.acmg_engine import recurrence as acmg_recurrence
            rec = acmg_recurrence.update_locked(list(sample_ids))
            changed = rec.get("added", []) + rec.get("updated", [])
            if changed or rec.get("removed"):
                _log(f"[acmg-recurrence] added/updated {len(changed)}, removed {len(rec.get('removed', []))}; "
                     f"{rec.get('patients')} WES patients")
        except Exception as rec_error:  # noqa: BLE001 — never fail a published job
            _log(f"[acmg-recurrence] update failed: {rec_error}")
        # In-house CNV frequency (NCKUH WES gCNV after the alt-aware fix, by reagent).
        try:
            from ..services import cnv_recurrence
            cnv_rec = cnv_recurrence.update_locked(list(sample_ids))
            changed = cnv_rec.get("added", []) + cnv_rec.get("updated", [])
            if changed or cnv_rec.get("removed"):
                _log(f"[cnv-recurrence] added/updated {len(changed)}, removed {len(cnv_rec.get('removed', []))}; "
                     f"patients {cnv_rec.get('patients')}")
        except Exception as rec_error:  # noqa: BLE001 — never fail a published job
            _log(f"[cnv-recurrence] update failed: {rec_error}")
        # CYP2D6 結果不一致: keep the BAM evidence for the case page (advisory).
        if pipeline_type == "dragen":
            for sid in sample_ids:
                try:
                    from ..services import cyp2d6_check
                    if cyp2d6_check.needs_evidence(sid):
                        _log(f"[cyp2d6-evidence] {sid}: {cyp2d6_check.update_sample(sid)}")
                except Exception as evidence_error:  # noqa: BLE001 — never fail a published job
                    _log(f"[cyp2d6-evidence] {sid}: skipped: {evidence_error}")
        # 待分析清單 (secondary/tertiary modals): refresh in a detached process.
        try:
            from ..services import analysis_queue
            if analysis_queue.spawn_refresh():
                _log("[analysis-queue] refresh started")
        except Exception as queue_error:  # noqa: BLE001
            _log(f"[analysis-queue] refresh not started: {queue_error}")

        set_progress("promote", 1.0)
        _record_timing_profile(
            pipeline_type=pipeline_type,
            sample_kinds=sample_kinds,
            trace_path=TERTIARY_JOBS_DIR / job_id / "trace.txt",
            nextflow_elapsed=nextflow_elapsed,
            postprocessing_elapsed=postprocessing_elapsed,
            promote_elapsed=time.monotonic() - promote_started,
            flank_rescue_count=flank_rescue_count,
            flank_rescue_elapsed=flank_rescue_elapsed,
            pp_progress=pp_progress,
        )

        if args.with_prs:
            # Publish source identity first, but remain running through PRS.
            # The inline worker shares our sample ownership, never waits for it.
            _run_prs_postprocessing(samples, job_id)
        finished_at = _now()
        _set_step(job_id, "done", state="done", finished_at=finished_at,
                  progress_pct=100.0, progress_phase="done", progress_eta_seconds=None)
        from ..services import unregistered_samples
        unregistered_samples.refresh_samples(sample_ids)
        _log(f"[tertiary_run] DONE. samples={','.join(sample_ids)}")
        job_succeeded = True
        return 0

    except (SystemExit, KeyboardInterrupt):
        _update(job_id, state='cancelled', finished_at=_now())
        _log('[tertiary_run] CANCELLED')
        return 143
    except Exception as e:
        traceback.print_exc()
        _update(job_id,
                state="failed",
                error=str(e),
                finished_at=_now())
        _log(f"[tertiary_run] FAILED: {e}")
        return 1
    finally:
        if pp_ticker is not None:
            pp_ticker.stop()
        signal.signal(signal.SIGTERM, previous_main_sigterm)
        _release_nextflow_cache_lock(nextflow_cache_lock)
        _release_sample_locks(lock_handles)
        # Keep the work lease through transfer, rollback and temp removal.
        keep_backups = False
        if rollback_root is not None and rollback_root.is_dir():
            # A failed restoration must never be followed by deleting the
            # only remaining copy of the previous generation.
            keep_backups = not job_succeeded and any(
                files or any((Path(parent)/d).is_symlink() for d in dirs)
                for parent, dirs, files in os.walk(rollback_root))
        for path in (runtime_job, publication_root, rollback_root):
            if keep_backups and path in (publication_root, rollback_root):
                _log(f'[rollback] retained recovery files: {path}')
                continue
            if path is not None and path.is_dir():
                shutil.rmtree(path, ignore_errors=True)
        for key, value in previous_environment.items():
            if value is None:
                os.environ.pop(key, None)
            else:
                os.environ[key] = value
        work_lease.close()


if __name__ == "__main__":
    raise SystemExit(main())
