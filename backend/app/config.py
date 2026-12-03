"""Path / env config.

Layout (production):
    NGS_UI/                    ← NGS_UI_HOME
    ├── NGS-UI/                ← REPO_ROOT (this git checkout)
    ├── vcf/                   ← per-sample VCFs
    ├── tertiary_output/       ← legacy per-sample UI tree during migration
    └── data/                  ← server runtime state (users.db, jobs/, …)

New tertiary output is unified under /datalake_Intermediate/pipeline/
tertiary_output (overridable independently); other runtime paths remain
derived from NGS_UI_HOME.  Datalake defaults use the shared /datalake_*
mounts when present and fall back to the old /home/datalake_* mounts
(services/host_paths.py).

Reference databases and tools (the former NGS_UI_HOME/biotools) live on each
host's local disk under NGS_UI_BIOTOOLS_DIR, by default
/home/pipeline/reference/hg38/ngs_ui (see app.default_paths).
"""
import os
from pathlib import Path

from . import default_paths
from .services import host_paths

REPO_ROOT = Path(__file__).resolve().parents[2]


def _env_int(name: str, default: int, *, minimum: int | None = None) -> int:
    raw = os.environ.get(name)
    if raw in (None, ""):
        return default
    try:
        value = int(raw)
    except ValueError:
        return default
    if minimum is not None and value < minimum:
        return minimum
    return value

# Default: parent of the repo only for the production-style
# NGS_UI/NGS-UI checkout. A standalone checkout named NGS-UI (for
# example ~/Desktop/NGS-UI) must fall back to the repo itself; otherwise
# startup tries to create runtime dirs beside the checkout.
if "NGS_UI_HOME" in os.environ:
    NGS_UI_HOME = Path(os.environ["NGS_UI_HOME"])
elif REPO_ROOT.name == "NGS-UI" and REPO_ROOT.parent.name == "NGS_UI":
    NGS_UI_HOME = REPO_ROOT.parent
else:
    NGS_UI_HOME = REPO_ROOT

# Host-local reference tree (same path on every host): the pipeline reference
# and, below it, the platform's databases and tools (formerly NGS_UI_HOME/
# biotools).  Reading these from the datalake made post-processing 3x slower.
REF_DIR = default_paths.ref_dir()
BIOTOOLS_DIR = default_paths.biotools_dir()

# Custom gene panels created in the UI.  Kept under NGS_UI_HOME (shared by all
# hosts) rather than in the repo, so each host may run its own checkout.
# Panels shipped with the code stay in CUSTOM_GENE_PANELS_DIR (repo).
USER_CUSTOM_PANELS_DIR = Path(os.environ.get(
    "NGS_UI_USER_CUSTOM_PANELS_DIR",
    NGS_UI_HOME / "custom_panels",
))

# Which server this process runs on.  DGM is the primary host (review, tertiary
# analysis); DGX is the standby host and runs secondary analysis.  Features that
# need internet access or a host-specific pipeline copy branch on this value.
# The systemd unit should always set it explicitly (deploy/hosts/*.env); an
# unset value keeps the historical single-host behaviour (dgm) and is reported
# by /api/host and the startup log.
HOST_ROLES = ("dgm", "dgx")
HOST_ROLE_EXPLICIT = bool((os.environ.get("NGS_UI_HOST") or "").strip())
HOST_ROLE = (os.environ.get("NGS_UI_HOST") or "dgm").strip().lower()
if HOST_ROLE not in HOST_ROLES:
    raise RuntimeError(
        f"NGS_UI_HOST must be one of {', '.join(HOST_ROLES)}; got {HOST_ROLE!r}"
    )

# Legacy UI-owned per-sample directory.  New samples keep both pipeline output
# and UI state below PIPELINE_OUT_ROOT; this root remains readable while old
# cases are migrated.  Keep the historical TERTIARY_OUTPUT_ROOT name as a
# compatibility alias for deployment scripts during the transition.
LEGACY_TERTIARY_OUTPUT_ROOT = Path(os.environ.get(
    "NGS_UI_LEGACY_TERTIARY_OUTPUT_ROOT",
    os.environ.get("TERTIARY_OUTPUT_ROOT", NGS_UI_HOME / "tertiary_output"),
))
TERTIARY_OUTPUT_ROOT = LEGACY_TERTIARY_OUTPUT_ROOT

TERTIARY_NF_WORK_ROOT = Path(os.environ.get(
    "NGS_UI_TERTIARY_NF_WORK_ROOT",
    NGS_UI_HOME / "nf_work",
))

# Generated docx reports — every export saves a copy here so reviewers
# can re-download or audit past versions without re-running the report.
REPORT_OUTPUT_DIR = Path(os.environ.get(
    "NGS_UI_REPORT_DIR",
    NGS_UI_HOME / "report",
))
REPORT_OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

# External research parameter bundle; never substitute a synthetic fixture.
PRS_BUNDLE = Path(os.environ.get(
    "NGS_UI_PRS_BUNDLE", BIOTOOLS_DIR / "prs/tw_chd_v1/bundle.json",
))

# Unified tertiary root. Nextflow writes 00-07 below each sample and NGS-UI
# writes derived/reviewer state to 08_postprocessing. NGS_UI_TERTIARY_ROOT is
# the preferred override; retain NGS_UI_PIPELINE_OUT_ROOT as an alias.
PIPELINE_OUT_ROOT = Path(os.environ.get(
    "NGS_UI_TERTIARY_ROOT",
    os.environ.get(
        "NGS_UI_PIPELINE_OUT_ROOT",
        host_paths.host_default("/datalake_Intermediate/pipeline/tertiary_output"),
    ),
))

# PRS reconstruction/Nextflow work is separate from published tertiary results.
# Never inherit the original research project's output root from its config.
PRS_WORK_ROOT = Path(os.environ.get(
    "NGS_UI_PRS_WORK_ROOT", TERTIARY_NF_WORK_ROOT / "prs",
))

# Previous Nextflow output root, read-only during migration.
LEGACY_PIPELINE_OUT_ROOT = Path(os.environ.get(
    "NGS_UI_LEGACY_PIPELINE_OUT_ROOT",
    "/home/pipeline/tertiary_output",
))

DATA_ROOT = Path(os.environ.get(
    "NGS_UI_DATA_ROOT",
    NGS_UI_HOME / "data",
))

MANUAL_ACMG_DB = Path(os.environ.get(
    "NGS_UI_MANUAL_ACMG_DB",
    DATA_ROOT / "manual_acmg.sqlite",
))

INDEX_PATH = Path(os.environ.get(
    "NGS_UI_INDEX_PATH",
    PIPELINE_OUT_ROOT / "_index.json",
))

# Parsed SNV payloads are Python dict-heavy and can be far larger than
# their TSV source. Cache compact review TSV payloads, but avoid retaining
# multi-GB complete annotation fallbacks in a long-lived uvicorn process.
SNV_CACHE_MAX = _env_int("NGS_UI_SNV_CACHE_MAX", 2, minimum=0)
SNV_CACHE_MAX_RAW_MB = _env_int("NGS_UI_SNV_CACHE_MAX_RAW_MB", 100, minimum=0)

VCF_DIR = Path(os.environ.get(
    "NGS_UI_VCF_DIR",
    NGS_UI_HOME / "vcf",
))

PHENOTYPE_DIR = Path(os.environ.get(
    "NGS_UI_PHENOTYPE_DIR",
    NGS_UI_HOME / "patient_phenotype",
))

# Original patient documents uploaded from the reviewer and phenotype tools.
# Keep binary medical records separate from the small, parseable phenotype
# sidecars so they can have their own backup, retention, and disk policy.
PATIENT_DOCUMENTS_DIR = Path(os.environ.get(
    "NGS_UI_PATIENT_DOCUMENTS_DIR",
    NGS_UI_HOME / "patient_documents",
))
# A value of 0 disables the reserve. There is intentionally no per-file size
# cap; uploads stream to disk and stop only before consuming this free-space
# reserve (or when the filesystem/proxy rejects the request).
PATIENT_DOCUMENTS_MIN_FREE_GB = _env_int(
    "NGS_UI_PATIENT_DOCUMENTS_MIN_FREE_GB",
    10,
    minimum=0,
)

# Uploaded "未完成報告清單" xlsx files + the derived roster.json that
# maps LIS_ID → {mrn, name, test_name, department}. The 載入新個案
# modal reads the roster to auto-fill MRN / 姓名 / Test type.
PATIENT_LIST_DIR = Path(os.environ.get(
    "NGS_UI_PATIENT_LIST_DIR",
    NGS_UI_HOME / "patient_list",
))

# Reference data for phenotype scoring + HPO search: hp.obo and
# phenotype_to_genes.txt stay under NGS_UI_HOME because they are large
# deploy-time data. Fixed WES-I / WES-II / WGS panel files are small,
# curated repo data so git pull can update them together with code.
PHENO_DATA_DIR = Path(os.environ.get(
    "NGS_UI_PHENO_DATA_DIR",
    NGS_UI_HOME / "phenotype_data",
))
GENE_DISEASE_TSV = Path(os.environ.get(
    "NGS_UI_GENE_DISEASE_TSV",
    PHENO_DATA_DIR / "gene_disease" / "gene_disease.tsv",
))
GENE_DISEASE_DB = Path(os.environ.get(
    "NGS_UI_GENE_DISEASE_DB",
    PHENO_DATA_DIR / "gene_disease" / "gene_disease.sqlite",
))
GENE_DISEASE_RAW_DIR = Path(os.environ.get(
    "NGS_UI_GENE_DISEASE_RAW_DIR",
    PHENO_DATA_DIR / "gene_disease" / "raw",
))
GENE_PANELS_DIR = Path(os.environ.get(
    "NGS_UI_GENE_PANELS_DIR",
    REPO_ROOT / "phenotype_data" / "gene_panels",
))
FIXED_PANELS_DIR = Path(os.environ.get(
    "NGS_UI_FIXED_PANELS_DIR",
    REPO_ROOT / "phenotype_data" / "fixed_panels",
))
CUSTOM_GENE_PANELS_DIR = Path(os.environ.get(
    "NGS_UI_CUSTOM_GENE_PANELS_DIR",
    REPO_ROOT / "phenotype_data" / "custom_panels",
))

# Delivered panel/HGNC/dead-zone package. It is intentionally small enough
# to live in the repo, but can be swapped at deploy time after panel/HGNC
# refreshes without touching application code.
NGS_PANEL_DEADZONE_DIR = Path(os.environ.get(
    "NGS_UI_PANEL_DEADZONE_DIR",
    REPO_ROOT / "ngs_panel_deadzone",
))


# Fixed GRCh38 GPN-MSA pre-computed score table.  The upstream dataset is a
# static, tabix-indexed five-column BGZF file (chrom/pos/ref/alt/score), so it
# intentionally has one stable path rather than an update/release hierarchy.
GPN_MSA_DB = Path(os.environ.get(
    "NGS_UI_GPN_MSA_DB",
    BIOTOOLS_DIR / "gpn_msa" / "scores.tsv.bgz",
))

# Fixed canonical hg38 GPN-Star V/M chromosome Parquet bundles (per-model manifest last).
GPN_STAR_DIR = Path(os.environ.get(
    "NGS_UI_GPN_STAR_DIR", BIOTOOLS_DIR / "gpn_star",
))

# GIAB / GA4GH genome-stratification BEDs (homopolymers, tandem repeats,
# segdups, low mappability, GC extremes, other difficult regions). Used by
# scripts/annotate_giab_strata.py to flag variants in difficult regions and
# by the variant card to badge them. BEDs are large and not committed; place
# them (plus strata_manifest.json) under this dir via download_giab_strata.sh.
GIAB_STRAT_DIR = Path(os.environ.get(
    "NGS_UI_GIAB_STRAT_DIR",
    BIOTOOLS_DIR / "giab_stratification",
))

# Local GeneBe ACMG database (bgzip TSV + lazy SQLite cache). It is always
# queried first; review-filtered misses can use the optional live API fallback.
# Large, not committed; placed under biotools.
GENEBE_DB = Path(os.environ.get(
    "NGS_UI_GENEBE_DB",
    BIOTOOLS_DIR / "genebe" / "genebe_hg38.tsv.gz",
))
GENEBE_API_CACHE = Path(os.environ.get(
    "NGS_UI_GENEBE_API_CACHE",
    GENEBE_DB.parent / "genebe_api_cache.sqlite",
))
GENEBE_API_PENDING_DIR = Path(os.environ.get(
    "NGS_UI_GENEBE_API_PENDING_DIR",
    GENEBE_DB.parent / "api_pending",
))

# Local LitVar2 literature database.  The official bulk JSON stays beside a
# slim SQLite index so tertiary post-processing never sends patient variants
# to an external lookup API.  A monthly systemd timer and the manual button in
# the tertiary modal both run the same atomic updater.
LITVAR2_DIR = Path(os.environ.get(
    "NGS_UI_LITVAR2_DIR",
    BIOTOOLS_DIR / "litvar2",
))
LITVAR2_BULK_PATH = Path(os.environ.get(
    "NGS_UI_LITVAR2_BULK_PATH",
    LITVAR2_DIR / "litvar2_variants.json.gz",
))
LITVAR2_DB = Path(os.environ.get(
    "NGS_UI_LITVAR2_DB",
    LITVAR2_DIR / "litvar2.sqlite",
))
LITVAR2_BULK_URL = os.environ.get(
    "NGS_UI_LITVAR2_BULK_URL",
    "https://ftp.ncbi.nlm.nih.gov/pub/lu/LitVar/litvar2_variants.json.gz",
)
LITVAR2_MANIFEST_PATH = LITVAR2_DIR / "litvar2_manifest.json"
LITVAR2_UPDATE_STATE_PATH = LITVAR2_DIR / "update_state.json"
LITVAR2_UPDATE_LOG_PATH = LITVAR2_DIR / "update.log"

# Latest public ClinVar short-variant snapshot used only by the NGS-UI
# post-processing comparison layer.  The immutable Nextflow annotation stays
# pinned to the clinical report release (2026-07-20); this database is refreshed
# weekly and may update the classifications shown in the reviewer UI.
CLINVAR_LATEST_DIR = Path(os.environ.get(
    "NGS_UI_CLINVAR_LATEST_DIR",
    BIOTOOLS_DIR / "clinvar_latest",
))
CLINVAR_LATEST_DB = Path(os.environ.get(
    "NGS_UI_CLINVAR_LATEST_DB",
    CLINVAR_LATEST_DIR / "clinvar_latest.sqlite",
))
CLINVAR_LATEST_VCF = Path(os.environ.get(
    "NGS_UI_CLINVAR_LATEST_VCF",
    CLINVAR_LATEST_DIR / "clinvar.vcf.gz",
))
CLINVAR_LATEST_URL = os.environ.get(
    "NGS_UI_CLINVAR_LATEST_URL",
    "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz",
)
CLINVAR_LATEST_MANIFEST_PATH = CLINVAR_LATEST_DIR / "clinvar_latest_manifest.json"
CLINVAR_LATEST_LOCK_PATH = CLINVAR_LATEST_DIR / ".update.lock"

# In-house allele frequency sites VCF (built from our own WGS cohort by
# scripts/inhouse_af/publish_af.py). scripts/annotate_inhouse_af.py joins its
# INHOUSE_AC/AN/AF into snv_indel.annotated.tsv for the SNV card. The backend
# also queries and caches the indexed chrM slice at runtime for Mitochondria
# cards (where AC/AN/AF mean carrier count/callable mito genomes/carrier
# frequency). Large + patient-derived, not committed; deploy under biotools via
# scripts/inhouse_af/deploy_inhouse_af_db.sh. Missing file = silently off.
INHOUSE_AF_DB = Path(os.environ.get(
    "NGS_UI_INHOUSE_AF_DB",
    BIOTOOLS_DIR / "inhouse_af" / "inhouse_af.hg38.vcf.gz",
))

# ACMG rule engine (docs/research/NGS_Integrated_Prioritization_Plan_v3.md
# §5.2). Reference tables built by scripts/acmg_engine/build_references.py
# (ClinVar variant_summary + ClinGen HI + MANE); the WES recurrence table is
# patient-derived server state, updated incrementally per WES case.
ACMG_REFS_DIR = Path(os.environ.get(
    "NGS_UI_ACMG_REFS_DIR",
    BIOTOOLS_DIR / "acmg_refs",
))
ACMG_WES_RECURRENCE_DB = Path(os.environ.get(
    "NGS_UI_ACMG_WES_RECURRENCE_DB",
    DATA_ROOT / "acmg_wes_recurrence.sqlite",
))

# OMIM annotation table (xlsx). Loaded once at first use and lazily
# reloaded when the file mtime changes. Empty value or missing file
# disables OMIM annotation; variants render with empty Disease lists.
OMIM_XLSX = Path(os.environ.get(
    "NGS_UI_OMIM_XLSX",
    NGS_UI_HOME / "OMIM" / "OMIM.xlsx",
))

# Platform-owned OMIM database (built once from OMIM.xlsx with
# `scripts/omim_db.py init`, then updated by adopting extension captures).
# When this file exists omim_store reads it instead of OMIM.xlsx.
OMIM_DB = Path(os.environ.get(
    "NGS_UI_OMIM_DB",
    NGS_UI_HOME / "OMIM" / "omim.sqlite",
))

# Raw OMIM page captures sent by the browser extension
# (reference/omim_capture). Append-only: one gzip JSON per capture
# under {dir}/{MIM}/ plus index.jsonl. Never committed to git.
OMIM_CAPTURE_DIR = Path(os.environ.get(
    "NGS_UI_OMIM_CAPTURE_DIR",
    NGS_UI_HOME / "OMIM" / "captures",
))

JOBS_DIR = DATA_ROOT / "jobs"
JOBS_DIR.mkdir(parents=True, exist_ok=True)

FRONTEND_DIR = Path(os.environ.get(
    "FRONTEND_DIR",
    REPO_ROOT / "frontend",
))

# ---- Bioinformatics tool paths (override via env on the server) ----

EXOMISER_HOME = Path(os.environ.get(
    "EXOMISER_HOME",
    BIOTOOLS_DIR / "exomiser-cli-14.1.0",
))
EXOMISER_JAR  = Path(os.environ.get(
    "EXOMISER_JAR",
    EXOMISER_HOME / "exomiser-cli-14.1.0.jar",
))
EXOMISER_PROPS = Path(os.environ.get(
    "EXOMISER_PROPS",
    EXOMISER_HOME / "application.properties",
))
EXOMISER_DATA_HG38 = Path(os.environ.get(
    "EXOMISER_DATA_HG38",
    EXOMISER_HOME / "data" / "2508_hg38",
))
EXOMISER_DATA_HG19 = Path(os.environ.get(
    "EXOMISER_DATA_HG19",
    EXOMISER_HOME / "data" / "2508_hg19",
))

LIRICAL_HOME = Path(os.environ.get(
    "LIRICAL_HOME",
    BIOTOOLS_DIR / "lirical-cli-2.2.1",
))
LIRICAL_JAR  = Path(os.environ.get(
    "LIRICAL_JAR",
    LIRICAL_HOME / "lirical-cli-2.2.1.jar",
))

JAVA_BIN  = os.environ.get("JAVA_BIN",  "java")
JAVA_OPTS = os.environ.get("JAVA_OPTS", "-Xms4g -Xmx16g")

REDIS_URL = os.environ.get("REDIS_URL", "redis://127.0.0.1:6379/0")

# NCKU intranet EMR (HIS phenotype list + APIM consultation gateway).
# Empty value disables every EMR-related code path so the UI can run
# off-network without raising. The legacy VIP_API.sh hard-coded this
# id; we now read it from systemd's Environment= so it lives outside
# the repo. EMR endpoints are intranet-only so this is currently
# secondary defense, not auth.
EMR_CLIENT_ID = os.environ.get("NGS_UI_EMR_CLIENT_ID", "")

# DRAGEN VCF roots scanned by /api/dragen/vcfs. Each entry is a path
# (with shell globs) — files matching `*hard-filtered.vcf.gz` under any
# of them show up as candidates in the 三級分析 modal. Override via env
# (`:`-separated list of paths/globs) when DRAGEN deposits land
# elsewhere.
DRAGEN_VCF_ROOTS = [
    Path(p) for p in os.environ.get(
        "NGS_UI_DRAGEN_VCF_ROOTS",
        host_paths.host_default("/datalake_Raw/datalake_Raw/Novaseq:/datalake_Intermediate/n102968"),
    ).split(":") if p
]
TERTIARY_JOBS_DIR = DATA_ROOT / "jobs" / "tertiary"
TERTIARY_JOBS_DIR.mkdir(parents=True, exist_ok=True)
# Existing deployments may still have completed jobs here. New runs
# write to TERTIARY_JOBS_DIR; the service keeps this path read-only.
LEGACY_DRAGEN_JOBS_DIR = DATA_ROOT / "jobs" / "dragen"

# In-house Nextflow ensemble pipeline outputs scanned by
# /api/dragen/vcfs under mode=inhouse. Per-sample layout:
#   <root>/.../<SID>/04_snv_indel/<SID>.ensemble.fixed.vcf.gz
#   <root>/.../<SID>/05_cnv_sv/<SID>.gcnv.vcf.gz
#   <root>/.../<SID>/05_cnv_sv/<SID>.delly.vcf.gz
#   <root>/.../<SID>/07_mitochondria/<SID>.mito.vcf.gz
# Override via env (`:`-separated). The 三級分析 modal anchors on the
# SNV/Indel VCF; the three siblings are discovered relative to it.
INHOUSE_VCF_ROOTS = [
    Path(p) for p in os.environ.get(
        "NGS_UI_INHOUSE_VCF_ROOTS",
        host_paths.host_default("/datalake_Intermediate/pipeline/nextflow_output"),
    ).split(":") if p
]

# Cached scan results for both DRAGEN + in-house VCF discovery. find(1)
# across the datalake can take 1–30 s; the modal reads this file
# directly so it opens instantly. A 🔄 button POSTs to
# /api/dragen/index/refresh to rescan on demand. Production also runs
# deploy/systemd/ngs-ui-file-index-update.timer every day at 02:00
# Asia/Taipei. The stale-on-open refresh remains as a fallback.
PIPELINE_VCF_INDEX_PATH = DATA_ROOT / "pipeline_vcf_index.json"
PIPELINE_VCF_INDEX_TTL_HOURS = 24

# Secondary-analysis FASTQ discovery and DGX-2 samplesheet creation.
# The UI server scans the server-mounted raw datalake paths and writes
# samplesheets into a DGX-readable staging tree. The generated launch
# command creates the final output dir as the DGX runner and copies the
# samplesheet there, avoiding owner/permission conflicts.
SECONDARY_WES_FASTQ_ROOTS = [
    Path(p) for p in os.environ.get(
        "NGS_UI_SECONDARY_WES_FASTQ_ROOTS",
        host_paths.host_default("/datalake_Raw/datalake_Raw/NextSeq2000:/datalake_Raw/datalake_Raw/Other/Reanalysis")
        + ":/datalake_Raw/Other/Reanalysis",
    ).split(":") if p
]
SECONDARY_WGS_FASTQ_ROOTS = [
    Path(p) for p in os.environ.get(
        "NGS_UI_SECONDARY_WGS_FASTQ_ROOTS",
        host_paths.host_default("/datalake_Raw/datalake_Raw/Novaseq"),
    ).split(":") if p
]
SECONDARY_OUTPUT_ROOT = Path(os.environ.get(
    "NGS_UI_SECONDARY_OUTPUT_ROOT",
    host_paths.host_default("/datalake_Intermediate/pipeline/nextflow_output"),
))
SECONDARY_SAMPLESHEET_STAGING_ROOT = Path(os.environ.get(
    "NGS_UI_SECONDARY_SAMPLESHEET_STAGING_ROOT",
    host_paths.host_default("/datalake_Intermediate/pipeline/nextflow_samplesheet_staging"),
))
SECONDARY_DGX_OUTPUT_ROOT = Path(os.environ.get(
    "NGS_UI_SECONDARY_DGX_OUTPUT_ROOT",
    "/datalake_Intermediate/pipeline/nextflow_output",
))
SECONDARY_DGX_SAMPLESHEET_STAGING_ROOT = Path(os.environ.get(
    "NGS_UI_SECONDARY_DGX_SAMPLESHEET_STAGING_ROOT",
    "/datalake_Intermediate/pipeline/nextflow_samplesheet_staging",
))
SECONDARY_DGX_RAW_ROOT = Path(os.environ.get(
    "NGS_UI_SECONDARY_DGX_RAW_ROOT",
    "/datalake_Raw/datalake_Raw",
))
SECONDARY_DGX_LAUNCH_ROOT = Path(os.environ.get(
    "NGS_UI_SECONDARY_DGX_LAUNCH_ROOT",
    "/datalake_Intermediate/pipeline/nextflow_launch",
))
SECONDARY_DGX_WORK_ROOT = Path(os.environ.get(
    "NGS_UI_SECONDARY_DGX_WORK_ROOT",
    "/raid/DGM/work",
))
SECONDARY_DGX_ENV_SCRIPT = os.environ.get(
    "NGS_UI_SECONDARY_DGX_ENV_SCRIPT",
    "/datalake_Intermediate/pipeline/pipeline_code/NGS2ndAnalysis_env.sh",
)
# Cached WES/WGS FASTQ discovery results. Production refreshes this
# every day at 02:00 Asia/Taipei via
# deploy/systemd/ngs-ui-file-index-update.timer; manual refresh,
# cold-start creation, and stale-on-open fallback remain available.
SECONDARY_FASTQ_INDEX_PATH = DATA_ROOT / "secondary_fastq_index.json"
FILE_INDEX_PATH = DATA_ROOT / "sample_file_index.sqlite"
SECONDARY_FASTQ_INDEX_TTL_HOURS = int(os.environ.get(
    "NGS_UI_SECONDARY_FASTQ_INDEX_TTL_HOURS",
    "24",
))
