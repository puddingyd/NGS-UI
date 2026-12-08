"""RQ worker entry point for re-running Exomiser + LIRICAL on a sample.

Steps (mirrors vcf-analysis-hg19.R §1303–§1510, ported to Python):

  1. Read sample_metadata.json → grab HPO, panels, vcf_path, build.
  2. Render `analysis_files/exomiser_input.yml` from the template, with
     vcf / hpoIds / genomeAssembly / outputDirectory filled in.
  3. java -jar exomiser-cli.jar --analysis exomiser_input.yml
       → produces exomiser_result.variants.tsv
  4. Render `analysis_files/lirical_input.yaml` similarly and run LIRICAL.
       → produces lirical_result.variant.tsv
  5. Parse both outputs and write the spec-compliant
     `exomiser_results.tsv` and `lirical_results.tsv` next to
     snv_indel.annotated.tsv.

All long steps update job_store every chunk so the UI poller sees
progress.
"""
from __future__ import annotations

import json
import shlex
import subprocess
import time
import traceback
from datetime import datetime, timezone
from pathlib import Path

import yaml

from .. import config
from ..config import JAVA_BIN, JAVA_OPTS, REPO_ROOT
from ..services import analyses_store, category_store, job_store, sample_layout, vcf_writer
from .results_parser import parse_exomiser_variants_tsv, parse_lirical_variant_tsv

EXOMISER_TEMPLATE = REPO_ROOT / "phenotype_reference" / "exomiser_input.yml"
LIRICAL_TEMPLATE  = REPO_ROOT / "phenotype_reference" / "lirical_input.yaml"


def exomiser_command(analysis_yml: Path) -> list[str]:
    """Java command for one Exomiser analysis.

    The data directory comes from this host's settings: a JVM system property
    overrides ``exomiser.data-directory`` in application.properties, which was
    written for one machine (DGM's old biotools path) but is shared by all.
    """
    return [
        JAVA_BIN, *shlex.split(JAVA_OPTS),
        f"-Dspring.config.location={config.EXOMISER_PROPS}",
        f"-Dexomiser.data-directory={config.EXOMISER_DATA_DIR}",
        "-jar", str(config.EXOMISER_JAR),
        "--analysis", str(analysis_yml),
    ]


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _log_perf(event: str, started: float, **fields) -> None:
    parts = [f"[perf] {event}", f"elapsed={time.perf_counter() - started:.3f}s"]
    parts.extend(f"{key}={value}" for key, value in fields.items())
    print(" ".join(parts), flush=True)


@category_store.serialized
def _write_meta_vcf_path(meta_path: Path, meta: dict, vcf: Path) -> None:
    path = str(vcf)
    try:
        current = json.loads(meta_path.read_text(encoding="utf-8")) or {}
    except (OSError, json.JSONDecodeError):
        current = dict(meta)
    if current.get("vcf_path") == path:
        meta.clear()
        meta.update(current)
        return
    updated = dict(current)
    updated["vcf_path"] = path
    updated["updated_at"] = _now()
    meta_path.write_text(
        json.dumps(updated, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    meta.clear()
    meta.update(updated)


def _read_yaml(path: Path) -> dict:
    return yaml.safe_load(path.read_text(encoding="utf-8")) or {}


def _write_yaml(path: Path, doc: dict) -> None:
    path.write_text(yaml.safe_dump(doc, sort_keys=False), encoding="utf-8")


def _append_log(log_path: Path, message: str) -> None:
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with log_path.open("a", encoding="utf-8") as logf:
        logf.write(f"\n# {_now()} {message}\n")


def _hpo_ids(hpo_list: list) -> list[str]:
    return [
        h["phenotype"] for h in (hpo_list or [])
        if isinstance(h, dict)
        and isinstance(h.get("phenotype"), str)
        and h["phenotype"].startswith("HP:")
    ]


def _render_exomiser_yml(
    template: Path,
    work_dir: Path,
    sample_id: str,
    vcf: Path,
    hpo_ids: list[str],
    assembly: str,
) -> tuple[Path, Path]:
    analysis_files = work_dir / "analysis_files"
    result_path = sample_layout.scoped_file(
        analysis_files,
        sample_id,
        "exomiser_result.variants.tsv",
        for_write=True,
    )
    doc = _read_yaml(template)
    analysis = doc.setdefault("analysis", {})
    analysis["genomeAssembly"] = assembly
    analysis["vcf"]    = str(vcf)
    analysis["hpoIds"] = hpo_ids
    output = doc.setdefault("outputOptions", {})
    output["outputDirectory"] = str(analysis_files)
    output["outputFileName"] = result_path.name.removesuffix(".variants.tsv")
    output["outputFormats"]   = ["TSV_VARIANT"]
    out = sample_layout.scoped_file(
        analysis_files,
        sample_id,
        "exomiser_input.yml",
        for_write=True,
    )
    out.parent.mkdir(parents=True, exist_ok=True)
    _write_yaml(out, doc)
    return out, result_path


def _render_lirical_yaml(template: Path, work_dir: Path, sample_id: str,
                         vcf: Path, hpo_ids: list[str]) -> Path:
    doc = _read_yaml(template)
    doc["sampleId"]       = sample_id
    doc["hpoIds"]         = hpo_ids
    doc["negatedHpoIds"]  = doc.get("negatedHpoIds") or []
    doc["vcf"]            = str(vcf)
    out = sample_layout.scoped_file(
        work_dir / "analysis_files",
        sample_id,
        "lirical_input.yaml",
        for_write=True,
    )
    out.parent.mkdir(parents=True, exist_ok=True)
    _write_yaml(out, doc)
    return out


def _run(cmd: list[str], log_path: Path, cwd: Path | None = None,
         timeout: int = 60 * 60) -> int:
    """Run a subprocess; tee stdout/stderr to a log file."""
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with log_path.open("a", encoding="utf-8") as logf:
        logf.write(f"\n# {_now()} $ {' '.join(shlex.quote(c) for c in cmd)}\n")
        logf.flush()
        try:
            proc = subprocess.run(
                cmd,
                cwd=str(cwd) if cwd else None,
                stdout=logf,
                stderr=subprocess.STDOUT,
                timeout=timeout,
                check=False,
            )
            return proc.returncode
        except subprocess.TimeoutExpired as e:
            logf.write(f"\n# {_now()} TIMEOUT after {timeout}s\n")
            if e.stdout:
                logf.write(str(e.stdout)[-4000:])
            if e.stderr:
                logf.write(str(e.stderr)[-4000:])
            logf.flush()
            return 124


def run_exomiser_lirical(job_id: str, sample_id: str) -> dict:
    """RQ worker entry. Updates job_store as it progresses.

    Reads VCF + genome_build from the patient's sample_metadata.json,
    reads HPO from the queued job's analysis version (legacy jobs use active), and
    writes every intermediate (analysis_files/) + sidecar
    (exomiser_results.tsv, lirical_results.tsv) into the version
    directory. Pre-migration samples (no analyses/ dir) fall back to
    the sample root so old layouts keep working.
    """
    sample_root = sample_layout.state_dir(sample_id)
    if not sample_root.is_dir():
        raise RuntimeError(f"sample dir not found: {sample_root}")

    meta_path = sample_layout.state_file(sample_id, "sample_metadata.json")
    meta = json.loads(meta_path.read_text(encoding="utf-8"))

    # HPO is a hard prerequisite for both tools. Check it before VCF
    # preparation so an old/stale queued job cannot waste time scanning a
    # large TSV or surface a misleading prepare-vcf failure after HPO was
    # cleared.
    # Pin both HPO and output directory to the queued version; another
    # reviewer can change active_analysis while this job is queued/running.
    record = job_store.read(job_id) or {}
    target = record.get("version") or analyses_store.active_version(sample_id)
    if target:
        analysis = analyses_store.read_version(sample_id, target)
        if analysis is None:
            job_store.update(job_id, {"status": "failed", "step": "version", "error": "analysis version not found"})
            raise RuntimeError(f"analysis version not found: {target}")
        hpo_list = analysis.get("hpo") or []
        work_dir = analyses_store.version_dir(sample_id, target)
    else:
        hpo_list = meta.get("hpo") or []
        work_dir = sample_root
    hpo_ids = _hpo_ids(hpo_list)
    if not hpo_ids:
        result = {
            "status": "succeeded",
            "step": "skipped:no-hpo",
            "finished_at": _now(),
            "skipped": True,
            "n_exomiser_variants": 0,
            "n_lirical_variants": 0,
        }
        job_store.update(job_id, result)
        return result

    # VCF is convention-driven: tertiary_output/{lis_id}/vcf_from_tsv.vcf.gz.
    # Registration no longer blocks on building it; this worker creates
    # or refreshes it in the background before invoking the tools.
    job_store.update(job_id, {
        "status": "running",
        "step": "exomiser:prepare-vcf",
        "started_at": _now(),
    })
    vcf_started = time.perf_counter()
    if vcf_writer.needs_rebuild(sample_id):
        vcf_writer.from_tsv(sample_id)
    vcf = vcf_writer.vcf_path_for(sample_id)
    if not vcf.is_file():
        raise RuntimeError(f"vcf not found after rebuild attempt: {vcf}")
    _write_meta_vcf_path(meta_path, meta, vcf)
    _log_perf(
        "exomiser_lirical.prepare_vcf",
        vcf_started,
        sample=sample_id,
        size=vcf.stat().st_size,
    )

    assembly = (meta.get("genome_build") or "hg38").lower()
    if assembly not in ("hg19", "hg38"):
        raise RuntimeError(f"unsupported genome_build: {assembly!r}")

    work_dir.mkdir(parents=True, exist_ok=True)
    log_path = sample_layout.scoped_file(
        work_dir / "analysis_files",
        sample_id,
        "rerun.log",
        for_write=True,
    )

    # ---- Exomiser ----
    job_store.update(job_id, {
        "status": "running",
        "step": "exomiser:render",
        "started_at": _now(),
    })
    try:
        exo_yml, exo_var_tsv = _render_exomiser_yml(
            EXOMISER_TEMPLATE,
            work_dir,
            sample_id,
            vcf,
            hpo_ids,
            assembly,
        )
    except Exception as e:
        _append_log(log_path, "ERROR during exomiser:render")
        _append_log(log_path, traceback.format_exc())
        job_store.update(job_id, {
            "status": "failed",
            "step": "exomiser:render",
            "error": str(e),
            "finished_at": _now(),
        })
        raise
    job_store.update(job_id, {"step": "exomiser:run"})
    exo_cmd = exomiser_command(exo_yml)
    rc = _run(exo_cmd, log_path, cwd=config.EXOMISER_HOME, timeout=2 * 60 * 60)
    if rc != 0:
        job_store.update(job_id, {"status": "failed", "step": "exomiser:run", "exit_code": rc})
        raise RuntimeError(f"Exomiser exited {rc}; see {log_path}")

    # ---- LIRICAL ----
    job_store.update(job_id, {"step": "lirical:render"})
    try:
        lir_yaml = _render_lirical_yaml(LIRICAL_TEMPLATE, work_dir, sample_id, vcf, hpo_ids)
    except Exception as e:
        _append_log(log_path, "ERROR during lirical:render")
        _append_log(log_path, traceback.format_exc())
        job_store.update(job_id, {
            "status": "failed",
            "step": "lirical:render",
            "error": str(e),
            "finished_at": _now(),
        })
        raise

    job_store.update(job_id, {"step": "lirical:run"})
    ed_dir = config.EXOMISER_DATA_HG38 if assembly == "hg38" else config.EXOMISER_DATA_HG19
    ed_flag = "-ed38" if assembly == "hg38" else "-ed19"
    lir_out_dir = work_dir / "analysis_files" / "lirical"
    lir_out_dir.mkdir(parents=True, exist_ok=True)
    lir_var_tsv = sample_layout.scoped_file(
        lir_out_dir,
        sample_id,
        "lirical_result.variant.tsv",
        for_write=True,
    )
    lir_cmd = [
        JAVA_BIN, *shlex.split(JAVA_OPTS),
        "-jar", str(config.LIRICAL_JAR),
        "yaml",
        "-y", str(lir_yaml),
        "--assembly", assembly,
        ed_flag, str(ed_dir),
        "-x", lir_var_tsv.name.removesuffix(".tsv"),
        "-o", str(lir_out_dir),
        "-f", "tsv",
    ]
    rc = _run(lir_cmd, log_path, timeout=60 * 60)
    if rc != 0:
        job_store.update(job_id, {"status": "failed", "step": "lirical:run", "exit_code": rc})
        raise RuntimeError(f"LIRICAL exited {rc}; see {log_path}")

    # ---- Parse results into spec-compliant sidecars ----
    job_store.update(job_id, {"step": "parse"})
    exo_results = sample_layout.scoped_file(
        work_dir,
        sample_id,
        "exomiser_results.tsv",
        for_write=True,
    )
    lir_results = sample_layout.scoped_file(
        work_dir,
        sample_id,
        "lirical_results.tsv",
        for_write=True,
    )
    n_exo = parse_exomiser_variants_tsv(exo_var_tsv, exo_results)
    n_lir = parse_lirical_variant_tsv(lir_var_tsv, lir_results)

    result = {
        "status":      "succeeded",
        "step":        "done",
        "finished_at": _now(),
        "n_exomiser_variants": n_exo,
        "n_lirical_variants":  n_lir,
    }
    job_store.update(job_id, result)
    return result
