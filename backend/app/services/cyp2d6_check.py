"""CYP2D6 不一致時的 BAM 證據提示（只供判讀者參考）。

When the platform (StellarPGx) and DRAGEN CYP2D6 calls differ, the DRAGEN BAM is
read once and the observations are kept in ``08_postprocessing/{LIS}.cyp2d6_evidence.json``;
the case page scores both current calls against them with ``cyp2d6_evidence``
(rule v3, per-position background from ``cyp2d6_site_noise.json``).  Nothing here
changes a call, a reviewer choice, its fingerprint or an exported report.

The file is written after a tertiary run is published (``dragen_run``) and by
``scripts/backfill_cyp2d6_evidence.py``.  A page load never reads a BAM.
"""
from __future__ import annotations

import functools
import json
import os
import re
import subprocess
import tempfile
from datetime import datetime, timezone
from pathlib import Path

from . import cyp2d6_evidence as rules
from . import host_paths, sample_layout

GENE = "CYP2D6"
NAME = "cyp2d6_evidence.json"  # derived, not pipeline-managed
SCHEMA = 1
MIN_BASE_DEPTH = 10.0
TIMEOUT = 900
NOISE_PATH = Path(__file__).with_name("cyp2d6_site_noise.json")

LABELS = {
    "dragen_strong": "支持 DRAGEN",
    "dragen": "偏向 DRAGEN",
    "inhouse_strong": "支持平台",
    "inhouse": "偏向平台",
    "both_fit": "兩邊都吻合，無法區分",
    "neither_fit": "兩邊都不吻合",
    "undecided": "無法判定",
    "same_fit": "拷貝組成相同，無法區分排列",
    "same_misfit": "拷貝組成相同，但都不吻合",
    "not_evaluable": "無法評估",
}


class EvidenceError(RuntimeError):
    """The BAM could not be read into usable evidence."""


@functools.lru_cache(maxsize=1)
def params() -> dict:
    noise = json.loads(NOISE_PATH.read_text(encoding="utf-8"))["site_noise"]
    return {**rules.PARAMS, "site_noise": noise}


# ---------------------------------------------------------------- source files
def dragen_bam(sample_id: str) -> Path | None:
    """``<run>/bam/{source}.bam`` beside the anchor VCF of a DRAGEN case, exact name only."""
    source = sample_layout._pipeline_source(sample_id)
    vcf = str(source.get("source_vcf_path") or "")
    if source.get("pipeline_type") != "dragen" or not vcf:
        return None
    run = Path(host_paths.localize(vcf)).parent.parent
    path = run / "bam" / f"{sample_layout.source_sample_id(sample_id)}.bam"
    indexed = any(p.is_file() for p in (Path(f"{path}.bai"), path.with_suffix(".bai")))
    return path if path.is_file() and indexed else None


def _source_key(sample_id: str) -> dict:
    source = sample_layout._pipeline_source(sample_id)
    return {"source_sample_id": sample_layout.source_sample_id(sample_id),
            "source_vcf_path": host_paths.canonical(source.get("source_vcf_path") or "")}


def read_record(sample_id: str) -> tuple[dict | None, str]:
    """(record, state); state is ready, missing or stale (another source／damaged file)."""
    path = sample_layout.state_file(sample_id, NAME)
    if not path.is_file():
        return None, "missing"
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
        usable = (isinstance(data, dict) and data.get("schema") == SCHEMA
                  and isinstance(data.get("obs"), dict)
                  and data["obs"].get("version") == rules.OBS_VERSION
                  and data.get("source") == _source_key(sample_id))
    except (OSError, ValueError):
        usable = False
    return (data, "ready") if usable else (None, "stale")


# ---------------------------------------------------------------- collection
def _checked_run(cmd: list[str]) -> str:
    """Like ``rules._run`` but a failed samtools call is an error, not zero depth."""
    try:
        done = subprocess.run(cmd, capture_output=True, text=True, errors="replace", timeout=TIMEOUT)
    except (OSError, subprocess.TimeoutExpired) as exc:
        raise EvidenceError(f"samtools 無法執行：{exc}") from exc
    if done.returncode:
        raise EvidenceError(f"samtools 失敗（exit {done.returncode}）：{done.stderr.strip()[-300:]}")
    return done.stdout


def _bam_signature(path: Path) -> dict:
    stat = path.stat()
    return {"path": host_paths.canonical(path), "size": stat.st_size, "mtime_ns": stat.st_mtime_ns}


def _write(path: Path, data: dict) -> None:
    fd, tmp = tempfile.mkstemp(prefix=f".{path.name}.", dir=path.parent)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            json.dump(data, handle, ensure_ascii=False)
        os.chmod(tmp, 0o664)
        os.replace(tmp, path)
    except BaseException:
        Path(tmp).unlink(missing_ok=True)
        raise


def update_sample(sample_id: str, *, force: bool = False, samtools: list[str] | None = None,
                  run=_checked_run) -> str:
    """Collect and store the evidence; returns ``written`` or ``current``."""
    bam = dragen_bam(sample_id)
    if bam is None:
        raise EvidenceError("找不到 DRAGEN BAM 或索引")
    signature = _bam_signature(bam)
    record, _state = read_record(sample_id)
    if record and record.get("bam") == signature and not force:
        return "current"
    if samtools is None:
        from .flank_rescue import samtools_command
        samtools = samtools_command([bam.parent])
    if not samtools:
        raise EvidenceError("找不到 samtools")
    obs = rules.collect(str(bam), samtools, run)
    if not obs.get("base") or obs["base"] < MIN_BASE_DEPTH:
        raise EvidenceError(f"基準區深度不足（{obs.get('base') or 0:.0f}X）")
    if not any(site["n"] for site in obs["sites"].values()):
        raise EvidenceError("CYP2D6 位點沒有讀數")
    if _bam_signature(bam) != signature:
        raise EvidenceError("讀取期間 BAM 有變動")
    obs["bam"] = signature["path"]
    _write(sample_layout.state_file(sample_id, NAME, for_write=True), {
        "schema": SCHEMA, "source": _source_key(sample_id), "bam": signature,
        "collected_at": datetime.now(timezone.utc).isoformat(timespec="seconds"), "obs": obs,
    })
    return "written"


def needs_evidence(sample_id: str) -> bool:
    """True for a DRAGEN case whose CYP2D6 calls are shown as 結果不一致."""
    if sample_layout._pipeline_source(sample_id).get("pipeline_type") != "dragen":
        return False
    from ..adapters.pgx_tsv import load_pgx
    from . import pgx_concordance
    report = sample_layout.pharmcat_json(sample_id)
    if not report.is_file():
        return False
    pgx = load_pgx(sample_layout.pgx_tsv(sample_id), report)
    pgx_concordance.attach(sample_id, pgx)
    row = pgx["concordance"]["genes"].get(GENE) or {}
    return "read_evidence" in row


# ---------------------------------------------------------------- display
def _plain(line: str) -> str:
    """Rule text for the page: our name for the platform side, no z scores."""
    line = re.sub(r"，?z [+-]?[\d.]+", "", line).replace("（）", "")
    return "平台 " + line[len("in-house "):] if line.startswith("in-house ") else line


def _reasons(result: dict, favoured: str | None) -> list[str]:
    lines = [_plain(line) for line in rules.explain(result)]
    # The misfits of the side the evidence speaks against come first.
    return sorted(lines, key=lambda line: bool(favoured) and line.startswith(favoured))


def evidence(sample_id: str, row: dict) -> dict:
    """What the case page shows for a CYP2D6 row with status ``different``."""
    record, state = read_record(sample_id)
    if record is None:
        return {"state": state}
    result = rules.compare(row.get("dragen_genotype") or None,
                           "; ".join(row.get("platform_genotypes") or []) or None,
                           record["obs"], params())
    verdict = result["verdict"]
    favoured = {"dragen": "DRAGEN", "inhouse": "平台"}.get(verdict.replace("_strong", ""))
    caution = ""
    if favoured:
        fit = result["dragen_fit" if favoured == "DRAGEN" else "inhouse_fit"]
        if not fit["fits"]:
            caution = f"{favoured} 的結果與讀數也不完全吻合，建議看 IGV"
    return {"state": "ready", "verdict": verdict, "label": LABELS.get(verdict, "無法評估"),
            "caution": caution, "reasons": _reasons(result, favoured),
            "error": "；".join(result[k] for k in ("dragen_error", "inhouse_error") if result.get(k)),
            "collected_at": record.get("collected_at") or "", "rule_version": result["version"]}
