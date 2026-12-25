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
NGS_UI_HOME = default_paths.ngs_ui_home()

# Host-specific locations (platform reference REF_DIR with BIOTOOLS_DIR =
# REF_DIR/ngs_ui below it, and the Nextflow work root) come from the per-host
# settings page (data/host_settings.json, app.default_paths) and are resolved on
# every access, so a change applies without a restart.  They and every path
# derived from them are served by __getattr__ at the end of this module.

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
HOST_ROLES = ("dgm", "dgx")          # known roles; other names (e.g. b200) are allowed
HOST_ROLE_EXPLICIT = bool((os.environ.get("NGS_UI_HOST") or "").strip())
HOST_ROLE = default_paths.host_name()
if not default_paths.HOST_RE.match(HOST_ROLE):
    raise RuntimeError(
        f"NGS_UI_HOST must be a short lower-case name such as dgm or dgx; got {HOST_ROLE!r}"
    )

# A host without internet access (DGX): updates that download (LitVar2, HPO)
# refuse here and the GeneBe live API is skipped.  Set in hosts/<host>.env.
HOST_OFFLINE = (os.environ.get("NGS_UI_OFFLINE") or "").strip().lower() in {"1", "true", "yes"}

# Legacy UI-owned per-sample directory.  New samples keep both pipeline output
# and UI state below PIPELINE_OUT_ROOT; this root remains readable while old
# cases are migrated.  Keep the historical TERTIARY_OUTPUT_ROOT name as a
# compatibility alias for deployment scripts during the transition.
LEGACY_TERTIARY_OUTPUT_ROOT = Path(os.environ.get(
    "NGS_UI_LEGACY_TERTIARY_OUTPUT_ROOT",
    os.environ.get("TERTIARY_OUTPUT_ROOT", NGS_UI_HOME / "tertiary_output"),
))
TERTIARY_OUTPUT_ROOT = LEGACY_TERTIARY_OUTPUT_ROOT


# Generated docx reports — every export saves a copy here so reviewers
# can re-download or audit past versions without re-running the report.
REPORT_OUTPUT_DIR = Path(os.environ.get(
    "NGS_UI_REPORT_DIR",
    NGS_UI_HOME / "report",
))
REPORT_OUTPUT_DIR.mkdir(parents=True, exist_ok=True)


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


LITVAR2_BULK_URL = os.environ.get(
    "NGS_UI_LITVAR2_BULK_URL",
    "https://ftp.ncbi.nlm.nih.gov/pub/lu/LitVar/litvar2_variants.json.gz",
)
CLINVAR_LATEST_URL = os.environ.get(
    "NGS_UI_CLINVAR_LATEST_URL",
    "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz",
)
# Reference databases below BIOTOOLS_DIR (GPN-MSA/Star, GIAB strata, GeneBe,
# LitVar2, ClinVar latest, in-house AF, ACMG engine tables): see _LAZY below.

ACMG_WES_RECURRENCE_DB = Path(os.environ.get(
    "NGS_UI_ACMG_WES_RECURRENCE_DB",
    DATA_ROOT / "acmg_wes_recurrence.sqlite",
))

# CNV 院內頻率 (NCKUH WES gCNV, old/new capture reagent kept apart).
CNV_RECURRENCE_DB = Path(os.environ.get(
    "NGS_UI_CNV_RECURRENCE_DB",
    DATA_ROOT / "cnv_recurrence.sqlite",
))
# Capture intervals for the capture-bp overlap; empty = gCNV PON interval
# list, then the Illumina Exome BED, under the pipeline reference folder.
CNV_RECURRENCE_TARGETS = os.environ.get("NGS_UI_CNV_RECURRENCE_TARGETS", "").strip()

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

# ---- Bioinformatics tool paths: EXOMISER_* / LIRICAL_* in _LAZY below ----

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
        host_paths.host_default("/datalake_Raw/datalake_Raw/Novaseq"),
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
SECONDARY_REANALYSIS_INTERMEDIATE_ROOT = Path(host_paths.host_default(
    "/datalake_Intermediate/Other/Reanalysis",
))
SECONDARY_WES_FASTQ_ROOTS = [
    Path(p) for p in os.environ.get(
        "NGS_UI_SECONDARY_WES_FASTQ_ROOTS",
        host_paths.host_default("/datalake_Raw/datalake_Raw/NextSeq2000:/datalake_Raw/datalake_Raw/Other/Reanalysis")
        + f":/datalake_Raw/Other/Reanalysis:{SECONDARY_REANALYSIS_INTERMEDIATE_ROOT}",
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
# Tertiary Nextflow pipeline this host runs (code, -profile, environment
# script).  DGM: /home/pipeline/tertiary_code with -profile dgm; DGX sets
# these in hosts/dgx.env (deploy/hosts/dgx.env.example).
TERTIARY_CODE_DIR = Path(os.environ.get("NGS_UI_TERTIARY_CODE_DIR", "/home/pipeline/tertiary_code"))
TERTIARY_PROFILE = (os.environ.get("NGS_UI_TERTIARY_PROFILE") or "dgm").strip()
TERTIARY_ENV_SCRIPT = os.environ.get(
    "NGS_UI_TERTIARY_ENV_SCRIPT", "/home/pipeline/pipeline_code/NGS2ndAnalysis_env.sh")
SECONDARY_DGX_ENV_SCRIPT = os.environ.get(
    "NGS_UI_SECONDARY_DGX_ENV_SCRIPT",
    "/datalake_Intermediate/pipeline/pipeline_code/NGS2ndAnalysis_env.sh",
)
# Start NGS-UI secondary batches from this host's web page (tmux on this
# host).  auto: only where the DGX work root, the environment script and
# tmux exist (DGX); 0 never; 1 always (still needs tmux).
SECONDARY_LAUNCH = (os.environ.get("NGS_UI_SECONDARY_LAUNCH") or "auto").strip().lower()
# Hosts that cannot run the batch themselves (DGM) start it on DGX over SSH:
# user@host (empty = off), the key, the label shown on the page, and the
# remote host's env file (only PATH, LANG and JAVA_BIN are read from it).
SECONDARY_SSH = (os.environ.get("NGS_UI_SECONDARY_SSH") or "").strip()
SECONDARY_SSH_KEY = Path(os.path.expanduser(
    os.environ.get("NGS_UI_SECONDARY_SSH_KEY") or "~/.ssh/ngs_ui_dgx_ed25519"))
SECONDARY_SSH_HOST = (os.environ.get("NGS_UI_SECONDARY_SSH_HOST") or "dgx").strip() or "dgx"
SECONDARY_SSH_ENV_FILE = Path(
    os.environ.get("NGS_UI_SECONDARY_SSH_ENV_FILE")
    or str(NGS_UI_HOME / "hosts" / f"{SECONDARY_SSH_HOST}.env"))
# Web-launched batches: launch.json, the runner, the guard and tmux.log.
SECONDARY_JOBS_DIR = DATA_ROOT / "jobs" / "secondary"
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


# ---------------------------------------------------------------- host-specific paths
def _env(name: str):
    value = (os.environ.get(name) or "").strip()
    return Path(value) if value else None


def _get(name: str):
    """A host-specific value; honours a value set on the module (tests)."""
    value = globals().get(name)
    return value if value is not None else __getattr__(name)


_LAZY = {
    "REF_DIR": lambda: default_paths.ref_dir(),
    "BIOTOOLS_DIR": lambda: default_paths.biotools_dir(),
    "CONTAINERS_DIR": lambda: default_paths.containers_dir(),
    "PRS_RESOURCES_DIR": lambda: default_paths.prs_dir(),
    "TERTIARY_NF_WORK_ROOT": lambda: default_paths.nf_work_root(),
    # PRS reconstruction/Nextflow work is separate from published results.
    # Never inherit the original research project's output root from its config.
    "PRS_WORK_ROOT": lambda: _env("NGS_UI_PRS_WORK_ROOT") or _get("TERTIARY_NF_WORK_ROOT") / "prs",
    # External research parameter bundle; never substitute a synthetic fixture.
    "PRS_BUNDLE": lambda: _env("NGS_UI_PRS_BUNDLE") or _get("BIOTOOLS_DIR") / "prs/tw_chd_v1/bundle.json",
    # Fixed GRCh38 GPN-MSA score table (tabix BGZF) and GPN-Star V/M Parquet bundles.
    "GPN_MSA_DB": lambda: _env("NGS_UI_GPN_MSA_DB") or _get("BIOTOOLS_DIR") / "gpn_msa" / "scores.tsv.bgz",
    "GPN_STAR_DIR": lambda: _env("NGS_UI_GPN_STAR_DIR") or _get("BIOTOOLS_DIR") / "gpn_star",
    # GIAB genome-stratification BEDs + strata_manifest.json.
    "GIAB_STRAT_DIR": lambda: _env("NGS_UI_GIAB_STRAT_DIR") or _get("BIOTOOLS_DIR") / "giab_stratification",
    # Local GeneBe ACMG database (bgzip TSV + lazy SQLite cache) and API cache.
    "GENEBE_DB": lambda: _env("NGS_UI_GENEBE_DB") or _get("BIOTOOLS_DIR") / "genebe" / "genebe_hg38.tsv.gz",
    "GENEBE_API_CACHE": lambda: _env("NGS_UI_GENEBE_API_CACHE") or _get("GENEBE_DB").parent / "genebe_api_cache.sqlite",
    "GENEBE_API_PENDING_DIR": lambda: _env("NGS_UI_GENEBE_API_PENDING_DIR") or _get("GENEBE_DB").parent / "api_pending",
    # Local LitVar2 literature database (bulk JSON + slim SQLite).
    "LITVAR2_DIR": lambda: _env("NGS_UI_LITVAR2_DIR") or _get("BIOTOOLS_DIR") / "litvar2",
    "LITVAR2_BULK_PATH": lambda: _env("NGS_UI_LITVAR2_BULK_PATH") or _get("LITVAR2_DIR") / "litvar2_variants.json.gz",
    "LITVAR2_DB": lambda: _env("NGS_UI_LITVAR2_DB") or _get("LITVAR2_DIR") / "litvar2.sqlite",
    "LITVAR2_MANIFEST_PATH": lambda: _get("LITVAR2_DIR") / "litvar2_manifest.json",
    "LITVAR2_UPDATE_STATE_PATH": lambda: _get("LITVAR2_DIR") / "update_state.json",
    "LITVAR2_UPDATE_LOG_PATH": lambda: _get("LITVAR2_DIR") / "update.log",
    # Weekly ClinVar snapshot for the UI comparison layer (report stays 2026-07-20).
    "CLINVAR_LATEST_DIR": lambda: _env("NGS_UI_CLINVAR_LATEST_DIR") or _get("BIOTOOLS_DIR") / "clinvar_latest",
    "CLINVAR_LATEST_DB": lambda: _env("NGS_UI_CLINVAR_LATEST_DB") or _get("CLINVAR_LATEST_DIR") / "clinvar_latest.sqlite",
    "CLINVAR_LATEST_VCF": lambda: _env("NGS_UI_CLINVAR_LATEST_VCF") or _get("CLINVAR_LATEST_DIR") / "clinvar.vcf.gz",
    "CLINVAR_LATEST_MANIFEST_PATH": lambda: _get("CLINVAR_LATEST_DIR") / "clinvar_latest_manifest.json",
    "CLINVAR_LATEST_LOCK_PATH": lambda: _get("CLINVAR_LATEST_DIR") / ".update.lock",
    # In-house AF sites VCF (missing file = silently off).
    "INHOUSE_AF_DB": lambda: _env("NGS_UI_INHOUSE_AF_DB") or _get("BIOTOOLS_DIR") / "inhouse_af" / "inhouse_af.hg38.vcf.gz",
    # ACMG rule engine reference tables.
    "ACMG_REFS_DIR": lambda: _env("NGS_UI_ACMG_REFS_DIR") or _get("BIOTOOLS_DIR") / "acmg_refs",
    "EXOMISER_HOME": lambda: _env("EXOMISER_HOME") or _get("BIOTOOLS_DIR") / "exomiser-cli-14.1.0",
    "EXOMISER_JAR": lambda: _env("EXOMISER_JAR") or _get("EXOMISER_HOME") / "exomiser-cli-14.1.0.jar",
    "EXOMISER_PROPS": lambda: _env("EXOMISER_PROPS") or _get("EXOMISER_HOME") / "application.properties",
    # Passed to Exomiser as -Dexomiser.data-directory, overriding the path
    # written in application.properties (the same copy serves every host).
    "EXOMISER_DATA_DIR": lambda: _env("EXOMISER_DATA_DIR") or _get("EXOMISER_HOME") / "data",
    "EXOMISER_DATA_HG38": lambda: _env("EXOMISER_DATA_HG38") or _get("EXOMISER_DATA_DIR") / "2508_hg38",
    "EXOMISER_DATA_HG19": lambda: _env("EXOMISER_DATA_HG19") or _get("EXOMISER_DATA_DIR") / "2508_hg19",
    "LIRICAL_HOME": lambda: _env("LIRICAL_HOME") or _get("BIOTOOLS_DIR") / "lirical-cli-2.2.1",
    "LIRICAL_JAR": lambda: _env("LIRICAL_JAR") or _get("LIRICAL_HOME") / "lirical-cli-2.2.1.jar",
}


def __getattr__(name: str):
    try:
        factory = _LAZY[name]
    except KeyError:
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}") from None
    return factory()


def __dir__():
    return sorted(set(globals()) | set(_LAZY))
