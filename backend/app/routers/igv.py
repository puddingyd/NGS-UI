"""IGV.js helper endpoints — list candidate BAMs for a sample and
stream BAM/BAI files with HTTP range support so the browser-side
igv.js can read alignments directly.

BAMs live outside the NGS-UI tree. DRAGEN BAMs use the raw Novaseq
layout `<run>/bam/<sample>.bam`; in-house BAMs use the Nextflow layout
`<batch>/<sample>/02_alignment/<sample>.aligned.sorted.bam`. We
constrain reads to the configured root(s) and only allow BAM/BAI/CRAM
/CRAI extensions so this can't double as a generic file proxy. Login
required (same as the rest of /api).
"""
from __future__ import annotations

import json
import os
import re
from pathlib import Path
from urllib.parse import quote

from fastapi import APIRouter, Depends, HTTPException, Query, Request
from fastapi.responses import StreamingResponse

from .. import default_paths
from ..auth import current_user
from ..services import host_paths, igv_coverage, igv_siblings, sample_layout

router = APIRouter(
    prefix="/api/igv",
    tags=["igv"],
    dependencies=[Depends(current_user)],
)

# Where pipeline alignments live. Override via env on the dev box.
_INHOUSE_BAM_ROOTS = [
    Path(p).resolve() for p in (
        os.environ.get("NGS_UI_INHOUSE_BAM_ROOT")
        or os.environ.get("NGS_UI_BAM_ROOT")
        or host_paths.host_default("/datalake_Intermediate/pipeline/nextflow_output")
    ).split(":") if p
]
_DRAGEN_BAM_ROOTS = [
    Path(p).resolve() for p in (
        os.environ.get("NGS_UI_DRAGEN_BAM_ROOT")
        or host_paths.host_default("/datalake_Raw/datalake_Raw/Novaseq:/datalake_Intermediate/n102968")
    ).split(":") if p
]
_ALL_BAM_ROOTS = tuple(dict.fromkeys([*_INHOUSE_BAM_ROOTS, *_DRAGEN_BAM_ROOTS]))

# Reference genome dir (fasta + .fai). Shipped to igv.js as a custom
# genome config so we can stay on hospital intranet — the default
# igv.js hg38 config points at AWS S3, which is firewalled here.
def _ref_dir() -> Path:
    """Resolved on each request: the platform reference may change on the
    settings page."""
    return Path(os.environ.get("NGS_UI_IGV_REF_DIR") or default_paths.ref_dir()).resolve()

_SID_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]{0,127}$")
_ALLOWED_SUFFIXES = (".bam", ".bai", ".cram", ".crai",
                     ".fa", ".fai", ".fasta", ".dict", ".gzi", ".2bit",
                     ".bw", ".bigwig")
_CHUNK = 1024 * 1024
_SIBLING_LIMIT = 2
_CHROM_RE = re.compile(r"^[A-Za-z0-9_.]{1,64}$")
_LEGACY_ALIAS_SUFFIXES = ("-dragen", "-nckuh", "-inhouse", "-WES", "-WGS")


def _validate_sid(sid: str) -> str:
    sid = (sid or "").strip()
    if not _SID_RE.match(sid):
        raise HTTPException(400, "invalid sample id")
    return sid


def _inhouse_bam_for(sid: str, batch: Path) -> Path | None:
    p = batch / sid / "02_alignment" / f"{sid}.aligned.sorted.bam"
    if p.is_file():
        return p
    align_dir = batch / sid / "02_alignment"
    if not align_dir.is_dir():
        return None
    hits = sorted(align_dir.glob("*.aligned.sorted.bam"))
    return hits[0] if len(hits) == 1 else None


def _dragen_bam_for(sid: str, run_dir: Path) -> Path | None:
    bam_dir = run_dir / "bam"
    if not bam_dir.is_dir():
        return None
    exact = bam_dir / f"{sid}.bam"
    if exact.is_file():
        return exact
    hits = [
        p for p in sorted(bam_dir.glob(f"{sid}*.bam"))
        if not p.name.endswith(".repeats.bam")
    ]
    return hits[0] if len(hits) == 1 else None


def _sample_id_from_dragen_bam(path: Path) -> str:
    name = path.name
    return name[:-len(".bam")] if name.endswith(".bam") else path.stem


def _sample_id_from_bam(path: Path) -> str:
    name = path.name
    if name.endswith(".aligned.sorted.bam"):
        return name[:-len(".aligned.sorted.bam")]
    if name.endswith(".bam"):
        return name[:-len(".bam")]
    return path.stem


def _bam_index_for(path: Path) -> Path | None:
    candidates = [
        Path(str(path) + ".bai"),
        path.with_suffix(".bai"),
    ]
    for p in candidates:
        if p.is_file():
            return p
    return None


def _path_ok(p: Path) -> bool:
    try:
        rp = p.resolve()
    except OSError:
        return False
    for root in (*_ALL_BAM_ROOTS, _ref_dir()):
        try:
            rp.relative_to(root)
            return True
        except ValueError:
            continue
    return False


def _dir_ok(p: Path) -> bool:
    try:
        rp = p.resolve()
    except OSError:
        return False
    for root in _ALL_BAM_ROOTS:
        try:
            rp.relative_to(root)
            return True
        except ValueError:
            continue
    return False


def _bam_entry(sid: str, batch: Path, path: Path, *, source: str) -> dict:
    index = _bam_index_for(path)
    return {
        "label":     f"{sid} ({batch.name})",
        "sample_id": sid,
        "batch":     batch.name,
        "path":      str(path),
        "index_path": str(index) if index else "",
        "source":    source,
    }


def _manual_bam_entry(path: Path, folder: Path) -> dict:
    sid = _sample_id_from_bam(path)
    index = _bam_index_for(path)
    batch = folder.parent.name if folder.name == "bam" else folder.name
    return {
        "label":     f"{sid} ({batch})",
        "sample_id": sid,
        "batch":     batch,
        "path":      str(path),
        "index_path": str(index) if index else "",
        "source":    "manual",
    }


def _bam_mtime(hit: dict) -> float:
    try:
        return Path(hit["path"]).stat().st_mtime
    except OSError:
        return 0.0


def _bam_hits(sid: str, *, source: str = "") -> list[dict]:
    out: list[dict] = []
    if source in ("", "inhouse", "nckuh"):
        for root in _INHOUSE_BAM_ROOTS:
            if not root.is_dir():
                continue
            for batch in sorted(root.iterdir()):
                if not batch.is_dir():
                    continue
                p = _inhouse_bam_for(sid, batch)
                if p:
                    out.append(_bam_entry(sid, batch, p, source="inhouse"))
    if source in ("", "dragen"):
        for root in _DRAGEN_BAM_ROOTS:
            if not root.is_dir():
                continue
            for run_dir in sorted(root.iterdir()):
                if not run_dir.is_dir():
                    continue
                p = _dragen_bam_for(sid, run_dir)
                if p:
                    out.append(_bam_entry(sid, run_dir, p, source="dragen"))
    out.sort(key=_bam_mtime, reverse=True)
    return out


def _sidecar_for(sid: str) -> dict:
    path = sample_layout.state_file(sid, "pipeline_source.json")
    try:
        data = json.loads(path.read_text(encoding="utf-8")) or {}
    except (OSError, json.JSONDecodeError):
        return {}
    return data if isinstance(data, dict) else {}


def _source_sid_from_sidecar(sid: str) -> str:
    data = _sidecar_for(sid)
    source_sid = str(data.get("source_sample_id") or "").strip()
    return source_sid if _SID_RE.match(source_sid) else ""


def _pipeline_type_from_sidecar(sid: str) -> str:
    sid_l = (sid or "").lower()
    if sid_l.endswith("-dragen"):
        return "dragen"
    if sid_l.endswith("-nckuh") or sid_l.endswith("-inhouse"):
        return "inhouse"
    raw = str(_sidecar_for(sid).get("pipeline_type") or "").strip().lower()
    if raw == "dragen":
        return "dragen"
    if raw in ("nckuh", "inhouse"):
        return "inhouse"
    return ""


def _folder_has_bams(folder: Path) -> bool:
    if not folder.is_dir():
        return False
    for p in folder.glob("*.bam"):
        if p.is_file() and not p.name.endswith(".repeats.bam"):
            return True
    return False


def _folder_has_inhouse_batch_bams(batch_dir: Path) -> bool:
    if not batch_dir.is_dir():
        return False
    for sample_dir in batch_dir.iterdir():
        if not sample_dir.is_dir():
            continue
        if _folder_has_bams(sample_dir / "02_alignment"):
            return True
    return False


def _bam_folder_entry(folder: Path, *, source: str, label: str) -> dict:
    return {
        "label": label,
        "dir": str(folder),
        "source": source,
    }


def _legacy_source_sid(sid: str, *, source: str = "") -> str:
    """Resolve UI sample aliases such as VAL-60-dragen → VAL-60."""
    candidates = [
        sid.removesuffix(suffix)
        for suffix in _LEGACY_ALIAS_SUFFIXES
        if sid.endswith(suffix)
    ]
    hits = [
        hit
        for candidate in candidates
        for hit in _bam_hits(candidate, source=source)
    ]
    return hits[0]["sample_id"] if hits else ""


def _resolve_primary_bam(sid: str) -> tuple[dict | None, str, str]:
    preferred_source = _pipeline_type_from_sidecar(sid)
    direct = _bam_hits(sid, source=preferred_source)
    if direct:
        return direct[0], sid, "exact"
    source_sid = _source_sid_from_sidecar(sid)
    if source_sid:
        hits = _bam_hits(source_sid, source=preferred_source)
        if hits:
            return hits[0], source_sid, "pipeline_source"
    legacy_sid = _legacy_source_sid(sid, source=preferred_source)
    if legacy_sid:
        hits = _bam_hits(legacy_sid, source=preferred_source)
        if hits:
            return hits[0], legacy_sid, "legacy_suffix"
    return None, sid, "not_found"


@router.get("/bams")
def list_bams(sample_id: str = Query(...), chrom: str = Query("", max_length=64)):
    """Find the BAM for `sample_id` plus 2 sibling BAMs from the same
    batch (for comparison viewing): the samples whose number is closest to
    the case, same sex first for chrX/chrY (`chrom`). `batch_samples` is
    the whole batch in that order for the "add another BAM" picker."""
    sid = _validate_sid(sample_id)
    if chrom and not _CHROM_RE.match(chrom):
        raise HTTPException(400, "invalid chromosome")
    primary, resolved_sid, resolution = _resolve_primary_bam(sid)
    ranked: list[dict] = []
    primary_sex = ""
    if primary:
        source = primary.get("source") or ""
        if source == "dragen":
            run_dir = Path(primary["path"]).parents[1]
            candidates = [s for s in _dragen_batch_entries(run_dir) if s["sample_id"] != resolved_sid]
        else:
            batch = Path(primary["path"]).parents[2]
            candidates = [s for s in _inhouse_batch_entries(batch) if s["sample_id"] != resolved_sid]
        ranked = igv_siblings.rank(resolved_sid, candidates, chrom=chrom, source=source)
        if igv_siblings.is_sex_chrom(chrom):
            primary_sex = igv_siblings.sample_sex(resolved_sid, source)
    return {
        "primary": primary,
        "primary_sex": primary_sex,
        "siblings": ranked[:_SIBLING_LIMIT],
        "batch_samples": ranked,
        "requested_sample_id": sid,
        "resolved_sample_id": resolved_sid,
        "resolution": resolution,
        "roots": [str(r) for r in _ALL_BAM_ROOTS],
        "dragen_roots": [str(r) for r in _DRAGEN_BAM_ROOTS],
        "inhouse_roots": [str(r) for r in _INHOUSE_BAM_ROOTS],
    }


def _inhouse_batch_entries(batch: Path) -> list[dict]:
    out = []
    for d in sorted(batch.iterdir()) if batch.is_dir() else []:
        if not d.is_dir():
            continue
        p = _inhouse_bam_for(d.name, batch)
        if p:
            out.append(_bam_entry(d.name, batch, p, source="inhouse"))
    return out


def _dragen_batch_entries(run_dir: Path) -> list[dict]:
    bam_dir = run_dir / "bam"
    out = []
    for p in sorted(bam_dir.glob("*.bam")) if bam_dir.is_dir() else []:
        if p.name.endswith(".repeats.bam"):
            continue
        out.append(_bam_entry(_sample_id_from_dragen_bam(p), run_dir, p, source="dragen"))
    return out


@router.get("/batch-samples")
def list_batch_samples(batch: str = Query(...)):
    """List every sample with a BAM in the given batch — used by the
    "add another BAM" picker so reviewers can pull in any sibling."""
    batch = (batch or "").strip()
    if not re.match(r"^[A-Za-z0-9_.\-]{1,64}$", batch):
        raise HTTPException(400, "invalid batch name")
    out: list[dict] = []
    for root in _INHOUSE_BAM_ROOTS:
        out.extend(_inhouse_batch_entries(root / batch))
    for root in _DRAGEN_BAM_ROOTS:
        out.extend(_dragen_batch_entries(root / batch))
    return {"batch": batch, "samples": out}


@router.get("/bam-folder")
def list_bam_folder(dir: str = Query(...)):
    """List BAMs directly under a reviewer-provided server directory.

    The directory must still live under one of the configured BAM roots.
    We intentionally do not recurse; reviewers usually point this at a
    concrete run `bam/` folder, and non-recursive listing avoids
    accidentally sweeping unrelated data.
    """
    folder = Path(dir).expanduser()
    if not folder.is_dir():
        raise HTTPException(404, "folder not found")
    if not _dir_ok(folder):
        raise HTTPException(403, "folder is outside configured BAM roots")
    out = []
    for p in sorted(folder.glob("*.bam")):
        if p.name.endswith(".repeats.bam"):
            continue
        if p.is_file():
            out.append(_manual_bam_entry(p, folder))
    if not out:
        for sample_dir in sorted(folder.iterdir()):
            if not sample_dir.is_dir():
                continue
            align_dir = sample_dir / "02_alignment"
            if not align_dir.is_dir():
                continue
            for p in sorted(align_dir.glob("*.bam")):
                if p.is_file():
                    out.append(_manual_bam_entry(p, folder))
    out.sort(key=_bam_mtime, reverse=True)
    return {
        "dir": str(folder),
        "samples": out,
        "roots": [str(r) for r in _ALL_BAM_ROOTS],
    }


@router.get("/bam-folders")
def list_bam_folders(q: str = Query("", max_length=128), limit: int = Query(1000, ge=1, le=5000)):
    """List known server-side BAM folders for the IGV manual picker."""
    query = (q or "").strip().lower()
    out: list[dict] = []
    for root in _DRAGEN_BAM_ROOTS:
        if not root.is_dir():
            continue
        for run_dir in sorted(root.iterdir()):
            if not run_dir.is_dir():
                continue
            bam_dir = run_dir / "bam"
            if not _folder_has_bams(bam_dir):
                continue
            label = f"DRAGEN · {run_dir.name}"
            haystack = f"{label} {bam_dir}".lower()
            if query and query not in haystack:
                continue
            out.append(_bam_folder_entry(bam_dir, source="dragen", label=label))
            if len(out) >= limit:
                return {"folders": out, "truncated": True}
    for root in _INHOUSE_BAM_ROOTS:
        if not root.is_dir():
            continue
        for batch_dir in sorted(root.iterdir()):
            if not batch_dir.is_dir():
                continue
            if not _folder_has_inhouse_batch_bams(batch_dir):
                continue
            label = f"in-house · {batch_dir.name}"
            haystack = f"{label} {batch_dir}".lower()
            if query and query not in haystack:
                continue
            out.append(_bam_folder_entry(batch_dir, source="inhouse", label=label))
            if len(out) >= limit:
                return {"folders": out, "truncated": True}
    return {"folders": out, "truncated": False}


_COVERAGE_BAMS_MAX = 8


@router.get("/cnv-tracks")
def list_cnv_tracks(bam: list[str] = Query(...)):
    """Copy-number coverage files next to each BAM (CNV/SV IGV view).

    The IGV modal shows these for the whole event and only loads reads
    when the reviewer zooms in (see services/igv_coverage.py)."""
    if len(bam) > _COVERAGE_BAMS_MAX:
        raise HTTPException(400, "too many BAMs")
    out = []
    for raw in bam:
        p = Path(raw)
        if p.suffix.lower() != ".bam" or not _path_ok(p) or not p.is_file():
            out.append({"bam": raw, "tracks": []})
            continue
        tracks = [t for t in igv_coverage.tracks_for_bam(p) if _path_ok(Path(t["path"]))]
        out.append({"bam": raw, "tracks": tracks})
    return {"samples": out}


@router.get("/cnv-data")
def cnv_data(path: str = Query(...), chr: str = Query(...),
             start: int | None = Query(None, ge=0), end: int | None = Query(None, ge=0)):
    """One chromosome (or range) of a text coverage file (GATK denoised
    copy ratio, CNVkit .cnr/.cns, mosdepth regions)."""
    p = Path(path)
    if not igv_coverage.text_kind(p):
        raise HTTPException(400, "unsupported file type")
    if not _CHROM_RE.match(chr or ""):
        raise HTTPException(400, "invalid chromosome")
    if not p.is_file():
        raise HTTPException(404, "not found")
    if not _path_ok(p):
        raise HTTPException(403, "forbidden path")
    try:
        return igv_coverage.chromosome_data(p, chr, start, end)
    except (OSError, ValueError) as exc:
        raise HTTPException(422, f"無法讀取 {p.name}：{exc}")


@router.get("/baf-data")
def baf_data(path: str = Query(...), chr: str = Query(...)):
    """Folded B-allele frequency and het fraction for one chromosome,
    computed from the sample's small-variant VCF."""
    p = Path(path)
    if not igv_coverage.baf_kind(p):
        raise HTTPException(400, "unsupported file type")
    if not _CHROM_RE.match(chr or ""):
        raise HTTPException(400, "invalid chromosome")
    if not p.is_file():
        raise HTTPException(404, "not found")
    if not _path_ok(p):
        raise HTTPException(403, "forbidden path")
    try:
        return igv_coverage.baf_data(p, chr)
    except (OSError, ValueError) as exc:
        raise HTTPException(422, f"無法讀取 {p.name}：{exc}")


# Common file names we've seen for the hg38 reference. First match wins.
_REF_FASTA_NAMES = (
    "hg38.fa", "hg38.fasta",
    "Homo_sapiens_assembly38.fasta",
    "GRCh38.fa", "GRCh38.fasta",
    "GRCh38.primary_assembly.genome.fa",
)


@router.get("/genome")
def igv_genome(build: str = Query("hg38")):
    """Return an igv.js custom-genome config pointing at our proxied
    reference fasta — hg38 only for now. The default igv.js hg38
    config points at AWS S3, which is blocked on the hospital network.

    Returns {ok: bool, config: {...}|null, fasta_path, fai_path, ...}.
    """
    if build != "hg38":
        raise HTTPException(400, "only hg38 supported")
    if not _ref_dir().is_dir():
        return {"ok": False, "reason": f"ref dir not found: {_ref_dir()}"}
    fasta = None
    for name in _REF_FASTA_NAMES:
        p = _ref_dir() / name
        if p.is_file():
            fasta = p
            break
    if fasta is None:
        # last-ditch: any .fa / .fasta in the dir
        for p in sorted(_ref_dir().iterdir()):
            if p.suffix.lower() in (".fa", ".fasta") and p.is_file():
                fasta = p
                break
    if fasta is None:
        return {"ok": False, "reason": f"no fasta under {_ref_dir()}"}
    fai = fasta.with_suffix(fasta.suffix + ".fai")
    if not fai.is_file():
        # Some refs are named hg38.fa + hg38.fai (no double-suffix).
        alt = fasta.with_suffix(".fai")
        if alt.is_file(): fai = alt
    if not fai.is_file():
        return {"ok": False, "reason": f"no .fai next to {fasta.name}"}
    return {
        "ok": True,
        "config": {
            "id":        "hg38",
            "name":      "Human (GRCh38/hg38)",
            "fastaURL":  f"/api/igv/file?path={quote(str(fasta), safe='')}",
            "indexURL":  f"/api/igv/file?path={quote(str(fai),   safe='')}",
        },
        "fasta_path": str(fasta),
        "fai_path":   str(fai),
        "ref_dir":    str(_ref_dir()),
    }


@router.get("/file")
def serve_file(request: Request, path: str = Query(...)):
    """Stream a BAM/BAI file with HTTP range support for igv.js."""
    p = Path(path)
    if not p.is_file():
        raise HTTPException(404, "not found")
    if not _path_ok(p):
        raise HTTPException(403, "forbidden path")
    if p.suffix.lower() not in _ALLOWED_SUFFIXES:
        raise HTTPException(400, "unsupported file type")

    size = p.stat().st_size
    rng = request.headers.get("range")
    if not rng:
        def whole():
            with p.open("rb") as fh:
                while True:
                    b = fh.read(_CHUNK)
                    if not b: break
                    yield b
        return StreamingResponse(
            whole(),
            media_type="application/octet-stream",
            headers={"content-length": str(size), "accept-ranges": "bytes"},
        )

    m = re.match(r"bytes=(\d+)-(\d*)", rng.strip())
    if not m:
        raise HTTPException(416, "invalid range")
    start = int(m.group(1))
    end   = int(m.group(2)) if m.group(2) else size - 1
    end   = min(end, size - 1)
    if start > end:
        raise HTTPException(416, "range out of bounds")
    length = end - start + 1

    def part():
        with p.open("rb") as fh:
            fh.seek(start)
            remaining = length
            while remaining > 0:
                b = fh.read(min(_CHUNK, remaining))
                if not b: break
                remaining -= len(b)
                yield b

    return StreamingResponse(
        part(),
        status_code=206,
        media_type="application/octet-stream",
        headers={
            "content-range":  f"bytes {start}-{end}/{size}",
            "content-length": str(length),
            "accept-ranges":  "bytes",
        },
    )
