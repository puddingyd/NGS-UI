import html
import logging
import threading

from fastapi import FastAPI, Request
from fastapi.responses import FileResponse, HTMLResponse, JSONResponse, RedirectResponse
from fastapi.staticfiles import StaticFiles
from starlette.middleware.gzip import GZipMiddleware
from starlette.middleware.sessions import SessionMiddleware

from .config import FRONTEND_DIR, PHENO_DATA_DIR
from .routers import acmg, admin, analyses, analysis_queue, auth, inhouse_common_lists, documents, dragen, emr, files, hla, host, igv, jobs, omim_capture, phenotype, phenotype_tool, pheno_engine, prs, references, samples, secondary, somatic
from .services import (
    active_host,
    clinvar_mito,
    host_info,
    host_settings,
    hpo_ontology,
    hpo_update,
    inhouse_af_mito,
    manual_acmg,
    omim_store,
    patient_phenotype_store,
    phenotype_scorer,
    users,
    unregistered_samples,
)

app = FastAPI(title="NGS-UI", version="0.1.0")
logger = logging.getLogger(__name__)

# Large SNV JSON payloads compress well because field names repeat for
# every variant. Browsers negotiate and decompress gzip automatically.
app.add_middleware(GZipMiddleware, minimum_size=5000)

# 8 h session cookie; SameSite=Lax keeps third-party sites from
# silently impersonating the user while still letting the browser
# send the cookie on top-level GETs from internal links.
app.add_middleware(
    SessionMiddleware,
    secret_key=users.session_secret(),
    session_cookie="ngs_session",
    max_age=8 * 60 * 60,
    same_site="lax",
    https_only=False,  # internal hospital network may not be HTTPS yet
)


@app.middleware("http")
async def _only_active_host(request: Request, call_next):
    # Another host is serving (services/active_host.py): answer 503 instead
    # of reading or writing the shared data.
    if active_host.blocked() and request.url.path not in active_host.ALLOWED_WHEN_BLOCKED:
        message = active_host.blocked_message()
        if request.url.path.startswith("/api/"):
            return JSONResponse({"detail": message}, status_code=503)
        return HTMLResponse(
            "<!doctype html><meta charset='utf-8'><title>NGS-UI 暫停服務</title>"
            "<body style='font-family:sans-serif;max-width:720px;margin:60px auto;line-height:1.7'>"
            f"<h2>NGS-UI 暫停服務</h2><p>{html.escape(message)}</p></body>",
            status_code=503)
    return await call_next(request)


def _warm_caches() -> None:
    # Repair missing patient files from already-saved registrations before
    # slow reference warm-up. The phenotype load endpoint can also recover
    # one MRN immediately if it arrives before this background pass finishes.
    try:
        result = patient_phenotype_store.backfill_registered()
        logger.info("patient phenotype backfill: created=%d errors=%d", result["created"], result["errors"])
    except Exception:
        logger.exception("patient phenotype backfill failed; lookup will retry")
    # Rebuild the small active Causative/Other registry from sample JSON before
    # the slower phenotype reference warm-up starts.
    try:
        manual_acmg.backfill_observations_from_samples()
    except Exception:
        pass
    try:
        from .services import cnv_recurrence
        changed = cnv_recurrence.backfill_marked()
        logger.info("cnv recurrence causative backfill: changed=%d", changed)
    except Exception:
        logger.exception("cnv recurrence causative backfill failed")
    # Parse hp.obo (~17 k terms) and load phenotype_to_genes.txt (~1 M
    # rows) once so subsequent requests don't pay the I/O cost.
    hpo_ontology.load()
    phenotype_scorer.load()
    # OMIM.xlsx (~17 k rows via openpyxl) takes ~2 s on first parse;
    # warming it here moves the cost off the first /samples/{id} call.
    # Failures are silent so a missing/misconfigured xlsx doesn't
    # block startup — sample loads will degrade to empty Disease cols.
    try:
        omim_store._ensure_loaded()
    except Exception:
        pass
    # Phenotype engine (knowledge base + match kernel, a few seconds): load
    # it here so the first "預測" click does not wait for it.
    try:
        from .services.pheno_engine import engine as pheno_engine_service
        pheno_engine_service.load_engine()
    except Exception:
        logger.exception("phenotype engine warm-up failed; it will load on first use")
    # Cache the chrM-only ClinVar VCF (~3 k rows) so the first Mito
    # variant load doesn't pay the ~100 ms parse cost. Silent on
    # failure — variants just get blank ClinVar fields until the
    # operator drops the VCF in and restarts.
    try:
        clinvar_mito._load()
    except Exception:
        pass
    # The whole-genome in-house AF VCF is large; use its tabix index to
    # cache only chrM records for Mitochondria cards. Missing DB/index/tools
    # silently disable this optional annotation.
    try:
        inhouse_af_mito._load()
    except Exception:
        pass


@app.on_event("startup")
def _start_cache_warm() -> None:
    if not active_host.start():
        # Another host serves: write nothing shared (no index refresh,
        # phenotype backfill or settings registration) until restarted.
        return
    # Keep HTTP startup fast: phenotype_to_genes.txt can take more than
    # a minute to parse on the deployment host. Loaders are thread-safe
    # and still fall back to synchronous loading if a request arrives
    # before this best-effort warm-up finishes.
    unregistered_samples.start_refresh()
    thread = threading.Thread(
        target=_warm_caches,
        name="startup-cache-warm",
        daemon=True,
    )
    thread.start()
    logger.info("started background cache warm-up")
    try:
        host_settings.register_this_host()
    except Exception:  # noqa: BLE001 — must never block startup
        logger.exception("host settings registration failed")
    try:
        info = host_info.summary()
        logger.info(
            "NGS-UI host=%s (explicit=%s) data_root=%s fstype=%s sqlite_journal=%s",
            info["host"], info["explicit"], info["storage"]["data_root"]["path"],
            info["storage"]["data_root"]["fstype"], info["storage"]["sqlite_journal"],
        )
        for warning in info["warnings"]:
            logger.warning("host check: %s", warning)
    except Exception:  # noqa: BLE001 — diagnostics must never block startup
        logger.exception("host check failed")


@app.on_event("shutdown")
def _release_active_host() -> None:
    active_host.stop()


@app.get("/api/healthz")
def healthz():
    # Public, so monitoring can probe the service before login.
    return {"ok": True}


app.include_router(auth.router)
app.include_router(admin.router)
app.include_router(samples.router)
app.include_router(acmg.router)
app.include_router(analyses.router)
app.include_router(phenotype.router)
app.include_router(phenotype_tool.router)
app.include_router(documents.router)
app.include_router(jobs.router)
app.include_router(emr.router)
app.include_router(dragen.router)
app.include_router(secondary.router)
app.include_router(files.router)
app.include_router(analysis_queue.router)
app.include_router(inhouse_common_lists.router)
app.include_router(host.router)
app.include_router(igv.router)
app.include_router(somatic.router)
app.include_router(hla.router)
app.include_router(prs.router)
app.include_router(prs.documentation_router)
app.include_router(omim_capture.router)
app.include_router(references.router)
app.include_router(pheno_engine.router)


# Friendly direct URL for the standalone HPO/panel tool: /phenotype
# (no trailing slash) → /phenotype/ which the static mount resolves
# to frontend/phenotype/index.html. Registered before the catch-all
# StaticFiles mount so it wins.
@app.get("/phenotype")
def _phenotype_tool_redirect():
    return RedirectResponse("/phenotype/")


@app.get("/phenotype/hpo_data.json")
def _phenotype_tool_hpo_data():
    """The /phenotype/ term list: the copy rebuilt by "更新 HPO" when present."""
    updated = PHENO_DATA_DIR / hpo_update.PICKER_DATA
    path = updated if updated.is_file() else FRONTEND_DIR / "phenotype" / "hpo_data.json"
    return FileResponse(path, media_type="application/json", headers={"Cache-Control": "no-cache"})


@app.get("/omim")
def _omim_page_redirect():
    return RedirectResponse("/omim/")


# The OMIM page used to live at /omim-capture/; keep old links working.
@app.get("/omim-capture")
@app.get("/omim-capture/{rest:path}")
def _omim_capture_old_url(rest: str = ""):
    return RedirectResponse(f"/omim/{rest}", status_code=301)


class _RevalidatedStatic(StaticFiles):
    """Pages, scripts and styles: the browser asks again on every load.

    Without a Cache-Control header browsers may keep using an old app.js for
    hours after an update (heuristic caching, even on a normal reload).  With
    no-cache they revalidate with the ETag and get 304 when nothing changed.
    """

    async def get_response(self, path, scope):
        response = await super().get_response(path, scope)
        response.headers.setdefault("Cache-Control", "no-cache")
        return response


if FRONTEND_DIR.exists():
    app.mount("/", _RevalidatedStatic(directory=str(FRONTEND_DIR), html=True), name="frontend")
