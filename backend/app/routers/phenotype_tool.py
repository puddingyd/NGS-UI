"""Public endpoints for the standalone 輸入臨床表徵 tool (served at
/phenotype/).

This router has NO auth dependency on purpose — the tool runs on the
hospital intranet and clinicians use it without logging in (only the
analysis app gates behind auth). Writes are constrained: MRN / LIS_ID
must be short alphanumeric tokens, the filename is built from those
validated parts (so no path traversal), and the body size is capped.

Output txt lands in PHENOTYPE_DIR as {mrn}_phenotype.txt whenever an MRN is
available. LIS-only naming remains a no-MRN fallback, and old LIS/MRN files
remain readable without being rewritten or deleted.
"""
from __future__ import annotations

import json
import re

from fastapi import APIRouter, HTTPException, Query, Response

from ..services import (
    clinical_presentation_store,
    hpo_ontology,
    panel_deadzone,
    patient_list_store,
    patient_phenotype_store,
    phenotype_scorer,
    sample_layout,
)

router = APIRouter(prefix="/api/phenotype-tool", tags=["phenotype-tool"])

def _check_token(name: str, value: str, *, required: bool) -> str:
    try:
        return patient_phenotype_store.check_token(
            name, value, required=required,
        )
    except ValueError as exc:
        raise HTTPException(400, str(exc)) from exc


@router.get("/panels")
def list_panels_public():
    """Gene-panel list for the tool's panel autocomplete (read-only)."""
    return phenotype_scorer.list_panels()


@router.get("/fixed-panels")
def list_fixed_panels():
    """Index of the WES-I / WES-II / WGS fixed panels for the new
    Gene-panels UI tabs. Built by scripts/import_fixed_panels.py into
    the repo's phenotype_data/fixed_panels/index.json; we just stream it.
    Returns {"series": []} on a clean dev box (no panels imported).
    """
    import json
    from ..config import FIXED_PANELS_DIR
    idx = FIXED_PANELS_DIR / "index.json"
    if not idx.is_file():
        return {"series": []}
    try:
        return json.loads(idx.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return {"series": []}


@router.get("/gene-list")
def gene_list(kind: str = Query("", pattern="^(|hpo|panel)$"), key: str = Query(..., min_length=1)):
    """Return canonical gene symbols for one HPO term or panel key."""
    data = phenotype_scorer.genes_for_key(key, kind)
    if not data.get("gene_count"):
        raise HTTPException(404, "找不到這個 HPO term / panel 的 gene list")
    return data


@router.get("/gene-memberships")
def gene_memberships(gene: str = Query(..., min_length=1, max_length=64)):
    """Find HPO terms and panels that contain one canonical gene symbol."""
    data = phenotype_scorer.memberships_for_gene(gene)
    for item in data.get("hpo", []):
        term = hpo_ontology.get(item.get("id", ""))
        if term:
            item["name"] = term.name
        else:
            item["name"] = ""
    return data


_GENE_SPLIT_RE = re.compile(r"[,\s]+")
_MAX_PANEL_GENES = 5000
_MAX_DEAD_ZONE_GENES = 10000


def _sort_dead_zone_entries(entries: list[dict]) -> list[dict]:
    def bucket(pct: float) -> int:
        if pct >= 70:
            return 0
        if pct >= 50:
            return 1
        if pct >= 30:
            return 2
        return 3

    return sorted(
        entries,
        key=lambda e: (
            bucket(float(e.get("cds_dead_pct") or 0)),
            -float(e.get("cds_dead_pct") or 0),
            str(e.get("gene") or ""),
        ),
    )


@router.post("/dead-zone")
def dead_zone_for_gene_list(payload: dict):
    """Return WES/WGS cohort dead-zone rows for a supplied gene list.

    The phenotype drawer already has the canonical gene list, so this endpoint
    only runs when the reviewer explicitly asks for dead-zone rows. The large
    WES/WGS tables stay behind panel_deadzone's process LRU cache.
    """
    test_type = str((payload or {}).get("test_type") or "").upper()
    if test_type not in {"WES", "WGS"}:
        raise HTTPException(400, "test_type 必須是 WES 或 WGS")
    raw_genes = (payload or {}).get("genes") or []
    if isinstance(raw_genes, str):
        genes = [g for g in _GENE_SPLIT_RE.split(raw_genes) if g]
    elif isinstance(raw_genes, (list, tuple)):
        genes = [str(g or "").strip() for g in raw_genes if str(g or "").strip()]
    else:
        genes = []
    if len(genes) > _MAX_DEAD_ZONE_GENES:
        raise HTTPException(400, f"基因數過多（上限 {_MAX_DEAD_ZONE_GENES}）")
    hits = panel_deadzone.dead_zone_for_genes(test_type, genes)
    entries = _sort_dead_zone_entries([dict(v) for v in hits.values()])
    return {
        "test_type": test_type,
        "threshold": panel_deadzone.dead_zone_threshold(test_type),
        "gene_count": len(set(genes)),
        "entries": entries,
    }


@router.post("/custom-panel")
def create_custom_panel(payload: dict):
    """Create a reusable gene panel from a user-supplied gene list.

    Body: {name, genes}. `genes` may be a comma/whitespace-separated
    string or a list of strings. The name is sanitised server-side
    (non [A-Za-z0-9_-] runs → '_'); a collision with an existing panel
    is a 409. On success the panel file is written and the in-memory
    tables updated, so analysis can use it immediately. Returns
    {"name": <sanitised>, "n_genes": int}.
    """
    raw_genes = (payload or {}).get("genes", "")
    if isinstance(raw_genes, str):
        genes = [g for g in _GENE_SPLIT_RE.split(raw_genes) if g]
    elif isinstance(raw_genes, (list, tuple)):
        genes = []
        for chunk in raw_genes:
            genes.extend(g for g in _GENE_SPLIT_RE.split(str(chunk or "")) if g)
    else:
        genes = []
    if len(genes) > _MAX_PANEL_GENES:
        raise HTTPException(400, f"基因數過多（上限 {_MAX_PANEL_GENES}）")
    try:
        return phenotype_scorer.register_custom_panel(
            (payload or {}).get("name", ""),
            genes,
            source=(payload or {}).get("source", ""),
        )
    except ValueError as e:
        msg = str(e)
        # "已存在" → 409 Conflict; everything else is a bad request.
        raise HTTPException(409 if "已存在" in msg else 400, msg)


@router.post("/patient-link")
def save_patient_link(payload: dict):
    """Persist the pair explicitly submitted with the tool's Save button."""
    try:
        return patient_list_store.link_patient(
            mrn=(payload or {}).get("mrn", ""),
            code=(payload or {}).get("code", ""),
        )
    except patient_list_store.PatientLinkConflict as exc:
        raise HTTPException(409, str(exc)) from exc
    except ValueError as exc:
        raise HTTPException(400, str(exc)) from exc


@router.post("/save")
def save_phenotype_file(payload: dict):
    """Write the tool's generated phenotype.txt into PHENOTYPE_DIR.

    Body: {mrn, code (LIS_ID), content}. MRN is the canonical patient key;
    LIS_ID is retained only as a fallback when MRN is unavailable.
    """
    mrn  = _check_token("MRN",    (payload or {}).get("mrn", ""),  required=False)
    code = _check_token("LIS_ID", (payload or {}).get("code", ""), required=False)
    if not mrn and not code:
        raise HTTPException(400, "請至少提供 MRN 或 LIS_ID")
    try:
        return patient_phenotype_store.save_text(
            mrn=mrn,
            code=code,
            content=(payload or {}).get("content", ""),
        )
    except ValueError as exc:
        raise HTTPException(400, str(exc)) from exc


@router.post("/clinical-presentation/save")
def save_clinical_presentation(payload: dict):
    """Write patient-level Clinical presentation free text.

    MRN is the stable key. LIS_ID is accepted only as a fallback when no MRN
    is available.
    """
    try:
        return clinical_presentation_store.save(
            mrn=(payload or {}).get("mrn", ""),
            code=(payload or {}).get("code", ""),
            content=(payload or {}).get("content", ""),
        )
    except ValueError as e:
        raise HTTPException(400, str(e))


@router.get("/clinical-presentation/load")
def load_clinical_presentation(
    mrn:  str | None = Query(None),
    code: str | None = Query(None),
):
    """Return existing Clinical presentation sidecar text for editing."""
    try:
        data = clinical_presentation_store.load(code=code or "", mrn=mrn or "")
    except ValueError as e:
        raise HTTPException(400, str(e))
    if not data:
        raise HTTPException(404, "找不到對應的 Clinical presentation 檔")
    return data


def _mrn_for_code(code: str) -> str:
    """Resolve the patient key without scanning all registered samples."""
    base = patient_list_store.strip_ui_alias_suffix(code.removeprefix("8BB1"))
    # Exact registered specimen first; otherwise require an unambiguous MRN
    # across the caller-specific aliases and the hospital roster.
    def registered_mrn(sid: str) -> str:
        try:
            meta = json.loads(sample_layout.state_file(sid, "sample_metadata.json").read_text(encoding="utf-8"))
        except (FileNotFoundError, json.JSONDecodeError):
            return ""
        return str(meta.get("mrn") or "").strip() if isinstance(meta, dict) else ""

    exact = registered_mrn(code)
    if exact:
        return exact
    candidates = {registered_mrn(sid) for sid in (base, f"{base}-dragen", f"{base}-nckuh", f"{base}-inhouse") if sid and sid != code}
    candidates.add(str((patient_list_store.lookup(base) or {}).get("mrn") or "").strip())
    candidates.discard("")
    if len(candidates) > 1:
        raise HTTPException(409, "檢體編號對應多個病歷號，請輸入病歷號確認")
    return next(iter(candidates), "")


@router.get("/load")
def load_phenotype_file(
    response: Response,
    mrn:  str | None = Query(None),
    code: str | None = Query(None),
):
    """Return an existing phenotype.txt for editing.

    A code-only lookup resolves registered metadata / roster to the MRN.
    Lookup order: exact {mrn}_phenotype.txt → legacy LIS/MRN forms →
    recover a missing MRN file from registered samples' saved default analysis.
    404 when nothing matches.
    """
    code = _check_token("LIS_ID", code or "", required=False)
    mrn  = _check_token("MRN",    mrn  or "", required=False)
    if not code and not mrn:
        raise HTTPException(400, "請提供 LIS_ID 或 MRN")
    response.headers["Cache-Control"] = "no-store"
    try:
        if code and not mrn:
            mrn = _mrn_for_code(code)
        data = patient_phenotype_store.load(mrn=mrn, code=code)
    except ValueError as exc:
        raise HTTPException(400, str(exc)) from exc
    except OSError as exc:
        raise HTTPException(500, "病人 phenotype 補建或讀取失敗，請稍後重試") from exc
    if not data:
        raise HTTPException(404, "找不到對應的 phenotype 檔")
    return data
