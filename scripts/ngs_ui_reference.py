#!/usr/bin/env python3
"""Host-local NGS-UI reference tree: check, move and keep hosts in sync.

Plan: docs/ops/DGM_DGX_DUAL_HOST_PLAN.md section 0.6.  Every host keeps the
platform's databases and tools (the former NGS_UI_HOME/biotools) on its own
disk at the same path, NGS_UI_BIOTOOLS_DIR (default
/home/pipeline/reference/hg38/ngs_ui).  The datalake keeps a master copy that
offline hosts (DGX, B200) copy from.  Standard library only; run with the
system python3 as the service account.  Nothing changes without --apply.

  check                     Where every resource is read from, whether it
                            exists, and settings that still name an old
                            biotools location.
  relocate --from OLD [--to NEW] [--apply]
                            Move the contents of OLD into NEW by renaming (same
                            filesystem only: instant, modification times kept,
                            so no case is rebuilt).  Services and jobs must be
                            stopped.  Retired items stay in OLD.  data/prs_config.json
                            is rewritten (backup kept).  --rollback moves back.
  import-prs [--from DIR] [--apply]
                            Move the INTERVENE PRS resources (model, lock,
                            scorefiles, reference panel, dbSNP, containers,
                            Nextflow configs) from the research project into
                            ngs_ui/prs/intervene (rename when on the same
                            filesystem, else copy), turn their paths into
                            ${prs_dir} / @NGS_UI_PRS_DIR@ placeholders and
                            rewrite data/prs_config.json (backups kept).
  import-containers [--apply]
                            Copy the images NGS-UI runs into ngs_ui/containers
                            and rewrite data/somatic_config.json to
                            ${containers_dir} / ${ref_dir} / ${binds}.
  sync --push [--apply]     DGM: local tree → datalake master.
  sync --pull [--apply]     DGX/B200: datalake master → local tree.
                            rsync -a (times kept) with --delete; build work
                            directories and temporary files are not copied;
                            the GeneBe API cache (written while the service
                            runs) is copied as an SQLite snapshot.
  sync --push --apply --if-idle
                            What the DGM timer ngs-ui-reference-sync runs every
                            day: skip (exit 0) while a job of another host that
                            reads the master is queued or running.
"""
from __future__ import annotations

import argparse
import datetime
import fcntl
import hashlib
import json
import os
import re
import shutil
import sqlite3
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "backend"))
from app import default_paths  # noqa: E402  (standard library only)

DEFAULT_REF_DIR = "/home/pipeline/reference/hg38"
SUBDIR = "ngs_ui"
MARKER = ".ngs_ui_reference"            # in every tree a sync may write to
RECORD = ".ngs_ui_relocate.json"        # written by relocate, used by --rollback
MASTER_CANDIDATES = ("/datalake_Intermediate/pipeline/reference/hg38",
                     "/home/datalake_Intermediate/pipeline/reference/hg38")

# Not moved by relocate (unused; deleted later together with the old directory).
RETIRED = ("dbnsfp", "hg38_gnomad41_genome.txt", "hg38_gnomad41_genome.txt.idx",
           "gnomad", "AnnotSV")

# Never sent and never deleted on the receiving side: bookkeeping, the live
# SQLite (copied as a snapshot instead) and files a process may be using.
KEEP = (f"/{MARKER}", f"/{RECORD}", "/genebe/genebe_api_cache.sqlite",
        "*.tmp", ".*.tmp", "*.lock", "*-wal", "*-shm", "*-journal")
# rsync filter rules for sync (order matters; used with --delete-excluded, so
# "-" items are also removed from the receiving side).  inhouse_af keeps only
# the published VCF; its build work directories stay on DGM.
SYNC_FILTERS = (
    *(f"H {pattern}" for pattern in KEEP),
    *(f"P {pattern}" for pattern in KEEP),
    "+ /inhouse_af/", "+ /inhouse_af/inhouse_af.hg38.vcf.gz", "+ /inhouse_af/inhouse_af.hg38.vcf.gz.tbi",
    "- /inhouse_af/**",
    "- /genebe/api_pending/", "- *.backup",
    *(f"- /{name}" for name in RETIRED),
)
LIVE_SQLITE = ("genebe/genebe_api_cache.sqlite",)   # written in place while the service runs

# What check() looks for, relative to the biotools tree.
RESOURCES = (
    ("GeneBe main DB", "genebe/genebe_hg38.tsv.gz"),
    ("GeneBe SQLite cache", "genebe/genebe_hg38.sqlite"),
    ("GeneBe API cache", "genebe/genebe_api_cache.sqlite"),
    ("GeneBe API image", "genebe.sif"),
    ("GPN-MSA", "gpn_msa/scores.tsv.bgz"),
    ("GPN-Star M", "gpn_star/manifest.json"),
    ("GPN-Star V", "gpn_star/manifest.v.json"),
    ("SpliceAI SNV", "spliceai/spliceai_scores.raw.snv.hg38.vcf.gz"),
    ("SpliceAI indel", "spliceai/spliceai_scores.raw.indel.hg38.vcf.gz"),
    ("LitVar2", "litvar2/litvar2.sqlite"),
    ("ClinVar latest", "clinvar_latest/clinvar_latest.sqlite"),
    ("ClinVar chrM", "clinvar/clinvar_mito.vcf.gz"),
    ("In-house AF", "inhouse_af/inhouse_af.hg38.vcf.gz"),
    ("ACMG reference tables", "acmg_refs/acmg_refs.sqlite"),
    ("ClinVar case table", "acmg_refs/clinvar_cases.sqlite"),
    ("Gene AF table", "acmg_refs/gene_af.sqlite"),
    ("GIAB stratification", "giab_stratification/strata_manifest.json"),
    ("MANE summary", "MANE.GRCh38.v1.5.summary.txt.gz"),
    ("CDS candidate BED", "cds_combined.bed"),
    ("Exomiser", "exomiser-cli-14.1.0"),
    ("LIRICAL", "lirical-cli-2.2.1"),
    ("HLA database (T1K)", "hla/hla_dna_seq.fa"),
    ("PRS CHD bundle", "prs/tw_chd_v1/bundle.json"),
    ("PRS multi-disease", "prs/multi_v1"),
)
# Per-resource overrides; any of them pointing outside the tree is reported.
OVERRIDE_VARS = ("NGS_UI_BIOTOOLS_DIR", "NGS_UI_REF_DIR", "NGS_UI_GENEBE_DB", "NGS_UI_GENEBE_API_CACHE",
                 "NGS_UI_GPN_MSA_DB", "NGS_UI_GPN_STAR_DIR", "NGS_UI_GIAB_STRAT_DIR", "NGS_UI_LITVAR2_DIR",
                 "NGS_UI_LITVAR2_DB", "NGS_UI_CLINVAR_LATEST_DIR", "NGS_UI_INHOUSE_AF_DB",
                 "NGS_UI_ACMG_REFS_DIR", "NGS_UI_MANE_SUMMARY", "NGS_UI_CDS_CANDIDATE_BED",
                 "NGS_UI_PRS_BUNDLE", "NGS_UI_HLA_DB_DIR", "CLINVAR_MITO_VCF", "GENEBE_SIF", "EXOMISER_HOME", "LIRICAL_HOME")
PRS_SOURCE = "/home/n102968/2026_INTERVENE_PRS"   # research project the resources came from
PRS_LOCK = "pipeline/PGS004879_integrated_v2/method2_model_lock.json"
PRS_LOCK_SHA256 = "a3b2bb7a52762d3232cd7e72040b26470c882e5afce66d8e574edc9faeda1083"
# Everything NGS-UI's PRS reads, relative to the research project / ngs_ui/prs/intervene.
PRS_ITEMS = ("pipeline/PGS004879_integrated_v2", "sensitivity/canonical_v0", "resources/config",
             "resources/containers", "resources/dbsnp157", "resources/reference_panels",
             "resources/scorefiles")
JOB_PATTERNS = ("dragen_run", "postprocess_batch", "somatic_run", "hla_run", "prs_run", "pgx_reannotate",
                "build_engine_results", "hpo_update", "litvar2_update", "clinvar_latest",
                "exomiser-cli", "lirical-cli")


# A job of another host (DGX reads the master directly) blocks the daily push.
ACTIVE_STATUSES = {"queued", "running", "started", "cancelling"}
ACTIVE_FRESH_SECONDS = 12 * 3600   # state untouched this long = a crashed job
SYNC_LOCK = ".ngs_ui_sync.lock"    # in the tree being written; kept by the filters


def say(text: str = "") -> None:
    print(text, flush=True)


def die(text: str) -> None:
    print("ERROR: " + text, file=sys.stderr, flush=True)
    sys.exit(1)


def default_home() -> Path:
    if os.environ.get("NGS_UI_HOME"):
        return Path(os.environ["NGS_UI_HOME"])
    repo = Path(__file__).resolve().parents[1]
    return repo.parent if repo.name == "NGS-UI" and repo.parent.name == "NGS_UI" else repo


def env_files(home: Path) -> dict[Path, dict[str, str]]:
    out = {}
    for path in sorted((home / "hosts").glob("*.env")):
        values = {}
        try:
            for line in path.read_text(encoding="utf-8").splitlines():
                key, sep, value = line.strip().partition("=")
                if sep and not key.startswith("#"):
                    values[key.strip()] = value.strip().strip('"').strip("'")
        except OSError:
            continue
        out[path] = values
    return out


def host_env(home: Path) -> dict[str, str]:
    """Settings of this host: its hosts/<NGS_UI_HOST>.env, then the environment."""
    host = (os.environ.get("NGS_UI_HOST") or "").strip()
    files = env_files(home)
    values = {}
    if host and home / "hosts" / f"{host}.env" in files:
        values.update(files[home / "hosts" / f"{host}.env"])
    elif len(files) == 1:
        values.update(next(iter(files.values())))
    for key in OVERRIDE_VARS:
        if os.environ.get(key):
            values[key] = os.environ[key]
    return values


def biotools_dir(env: dict[str, str]) -> Path:
    """This host's tree: an env override, else the settings page."""
    if env.get("NGS_UI_BIOTOOLS_DIR"):
        return Path(env["NGS_UI_BIOTOOLS_DIR"])
    if env.get("NGS_UI_REF_DIR"):
        return Path(env["NGS_UI_REF_DIR"]) / SUBDIR
    return default_paths.biotools_dir(env.get("NGS_UI_HOST") or None)


def default_master() -> Path:
    for base in MASTER_CANDIDATES:
        if Path(base).is_dir():
            return Path(base) / SUBDIR
    return Path(MASTER_CANDIDATES[-1]) / SUBDIR


def size_text(path: Path) -> str:
    try:
        if path.is_dir():
            return "dir"
        size = path.stat().st_size
    except OSError:
        return ""
    for unit in ("B", "K", "M", "G", "T"):
        if size < 1024 or unit == "T":
            return f"{size:.0f}{unit}" if unit == "B" else f"{size:.1f}{unit}"
        size /= 1024
    return ""


def old_location(path: str, tree: Path) -> bool:
    """A biotools-looking path that is not inside the current tree."""
    return "/biotools" in path and not (path == str(tree) or path.startswith(str(tree) + "/"))


# ---------------------------------------------------------------- check
def check(home: Path) -> int:
    env = host_env(home)
    tree = biotools_dir(env)
    say(f"NGS_UI_HOME  {home}")
    say(f"biotools     {tree}  ({'exists' if tree.is_dir() else 'MISSING'})")
    problems = 0
    say("\nResources")
    for label, rel in RESOURCES:
        path = tree / rel
        mark = "ok " if path.exists() else "-- "
        say(f"  {mark} {label:<24} {rel}  {size_text(path) if path.exists() else '(missing)'}")
    annotsv = tree.parent / "tertiary/annotsv_annotations/share/AnnotSV"
    say(f"  {'ok ' if annotsv.is_dir() else '-- '} {'AnnotSV annotations':<24} {annotsv}")
    for name in RETIRED:
        if (tree / name).exists():
            say(f"  note: retired item still in the tree: {name}")

    say("\nSettings that name a biotools path")
    for path, values in env_files(home).items():
        for key, value in sorted(values.items()):
            if key in OVERRIDE_VARS or "biotools" in value:
                old = old_location(value, tree) or (key == "NGS_UI_BIOTOOLS_DIR" and Path(value) != tree)
                problems += old
                say(f"  {'OLD' if old else 'ok '} {path.name}: {key}={value}")
    say("\nContainers (ngs_ui/containers)")
    for name in default_paths.CONTAINER_IMAGES:
        path = tree / default_paths.CONTAINERS_SUBDIR / name
        say(f"  {'ok ' if path.is_file() else '-- '} {name}")
    say("\nPRS resources (ngs_ui/prs/intervene)")
    for rel in PRS_ITEMS:
        path = tree / default_paths.PRS_SUBDIR / rel
        say(f"  {'ok ' if path.exists() else '-- '} {rel}")
    say("\nHost-specific paths left in shared settings (should be placeholders)")
    for name in ("prs_config.json", "somatic_config.json"):
        for value in json_strings(home / "data" / name):
            if value.startswith("/") and not value.startswith("${"):
                say(f"  note data/{name}: {value}")
    prs = home / "data" / "prs_config.json"
    for value in json_strings(prs):
        if "/biotools" in value or value.startswith(str(tree)):
            old = old_location(value, tree)
            problems += old
            say(f"  {'OLD' if old else 'ok '} {prs.relative_to(home)}: {value}")
    secrets = home / "secrets.env"
    if secrets.is_file():
        try:
            names = [line.split("=", 1)[0] for line in secrets.read_text(encoding="utf-8").splitlines()
                     if "=" in line and "biotools" in line.split("=", 1)[1]]
        except OSError:
            names = []
        for name in names:
            problems += 1
            say(f"  OLD secrets.env: {name}=… (value not shown)")
    say("\n" + ("No old biotools location in the settings." if not problems
                else f"{problems} setting(s) still name an old biotools location."))
    return 1 if problems else 0


def json_strings(path: Path) -> list[str]:
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return []
    out = []

    def walk(value):
        if isinstance(value, str):
            out.append(value)
        elif isinstance(value, dict):
            for item in value.values():
                walk(item)
        elif isinstance(value, list):
            for item in value:
                walk(item)
    walk(data)
    return out


# ---------------------------------------------------------------- guards
def active_services() -> list[str]:
    try:
        out = subprocess.run(["systemctl", "list-units", "--state=active,activating", "--no-legend",
                              "--plain", "ngs-ui*.service"], text=True, capture_output=True,
                             check=False).stdout
    except OSError:
        return []
    return [line.split()[0] for line in out.splitlines() if line.strip()]


def running_jobs() -> list[str]:
    hits = []
    for proc in Path("/proc").iterdir():
        if not proc.name.isdigit() or proc.name == str(os.getpid()):
            continue
        try:
            cmd = (proc / "cmdline").read_bytes().replace(b"\0", b" ").decode(errors="replace").strip()
        except OSError:
            continue
        if any(p in cmd for p in JOB_PATTERNS) and "ngs_ui_reference" not in cmd:
            hits.append(f"pid {proc.name}: {cmd[:160]}")
    return hits


def other_host_jobs(home: Path, me: str, now: float | None = None) -> list[str]:
    """Queued/running background jobs another host started (from the shared
    job state files).  States untouched for ACTIVE_FRESH_SECONDS are ignored:
    a running job rewrites its state far more often."""
    now = datetime.datetime.now().timestamp() if now is None else now
    data = Path(os.environ.get("NGS_UI_DATA_ROOT") or home / "data")
    jobs = data / "jobs"
    hits = []
    for path in sorted([*jobs.glob("*/*/state.json"), *jobs.glob("*.json")]):
        try:
            age = now - path.stat().st_mtime
            state = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
        if not isinstance(state, dict) or age > ACTIVE_FRESH_SECONDS:
            continue
        host = state.get("host")
        if not isinstance(host, str) or not host or host == me:
            continue
        if str(state.get("status") or "").lower() in ACTIVE_STATUSES:
            hits.append(f"{host}: {path.relative_to(jobs)} ({state.get('status')})")
    return hits


def ensure_quiet(force: bool, need_services_stopped: bool) -> None:
    blockers = running_jobs()
    if need_services_stopped:
        blockers = [f"service running: {u}" for u in active_services()] + blockers
    if blockers and not force:
        for line in blockers:
            say("  " + line)
        die("stop the services / wait for the jobs above first (or pass --force)")


# ---------------------------------------------------------------- relocate
def rewrite_prs_config(home: Path, prefixes: list[str], target: Path, apply: bool) -> Path | None:
    path = home / "data" / "prs_config.json"
    try:
        text = path.read_text(encoding="utf-8")
    except OSError:
        return None
    new = text
    for prefix in prefixes:
        new = re.sub(re.escape(prefix.rstrip("/")) + r'(?=[/"])', str(target), new)
    if new == text:
        return None
    say(f"  data/prs_config.json: biotools paths → {target}")
    if not apply:
        return path
    backup = path.with_name(path.name + ".bak-relocate-" + datetime.datetime.now().strftime("%Y%m%d-%H%M%S"))
    shutil.copy2(path, backup)
    tmp = path.with_name("." + path.name + ".tmp")
    tmp.write_text(new, encoding="utf-8")
    os.replace(tmp, path)
    return backup


def relocate(home: Path, source: Path, target: Path, apply: bool, force: bool) -> int:
    if not source.is_dir():
        die(f"{source} is not a directory")
    if (target / RECORD).exists():
        die(f"{target} already has {RECORD}; it was relocated before (use --rollback to undo)")
    parent = target if target.exists() else target.parent
    if not parent.is_dir():
        die(f"{parent} does not exist")
    if os.stat(source).st_dev != os.stat(parent).st_dev:
        die(f"{source} and {target} are on different filesystems; copy with rsync -a instead")
    entries = sorted(p for p in source.iterdir() if p.name not in RETIRED)
    retired = sorted(p.name for p in source.iterdir() if p.name in RETIRED)
    clash = [p.name for p in entries if (target / p.name).exists()]
    if clash:
        die(f"already in {target}: {', '.join(clash)}")
    say(f"move {len(entries)} item(s): {source} → {target}")
    for p in entries:
        say(f"   {p.name}")
    if retired:
        say(f"left in {source} (retired): {', '.join(retired)}")
    rewrite_prs_config(home, [str(source), str(home / 'biotools')], target, apply=False)
    if not apply:
        say("Preview only. Stop the services, then run again with --apply.")
        return 0
    ensure_quiet(force, need_services_stopped=True)
    if not target.exists():
        target.mkdir()
        os.chmod(target, 0o2775)
    moved = []
    record = {"from": str(source), "to": str(target), "items": moved,
              "time": datetime.datetime.now().isoformat(timespec="seconds"), "prs_backup": None}
    try:
        for p in entries:
            os.rename(p, target / p.name)
            moved.append(p.name)
    finally:
        (target / RECORD).write_text(json.dumps(record, indent=1), encoding="utf-8")
    backup = rewrite_prs_config(home, [str(source), str(home / 'biotools')], target, apply=True)
    record["prs_backup"] = str(backup) if backup else None
    (target / RECORD).write_text(json.dumps(record, indent=1), encoding="utf-8")
    (target / MARKER).touch()
    say(f"Moved {len(moved)} item(s). Undo: {Path(__file__).name} relocate --to {target} --rollback --apply")
    return 0


def rollback(target: Path, apply: bool, force: bool) -> int:
    try:
        record = json.loads((target / RECORD).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        die(f"no {RECORD} in {target}")
    source = Path(record["from"])
    say(f"move back {len(record['items'])} item(s): {target} → {source}")
    if record.get("prs_backup"):
        say(f"restore data/prs_config.json from {record['prs_backup']}")
    if not apply:
        say("Preview only. Run again with --apply.")
        return 0
    ensure_quiet(force, need_services_stopped=True)
    for name in record["items"]:
        if (target / name).exists() and not (source / name).exists():
            os.rename(target / name, source / name)
    if record.get("prs_backup"):
        backup = Path(record["prs_backup"])
        shutil.copy2(backup, backup.parent / "prs_config.json")
    (target / RECORD).rename(target / (RECORD + ".rolled-back"))
    say("Rolled back.")
    return 0


# ---------------------------------------------------------------- import-prs
def backup_name(path: Path, tag: str) -> Path:
    base = path.name + f".bak-{tag}-" + datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
    candidate, n = path.with_name(base), 1
    while candidate.exists():
        n += 1
        candidate = path.with_name(f"{base}-{n}")
    return candidate


def write_json(path: Path, data, tag: str) -> Path:
    """Atomically rewrite a JSON settings file, keeping a dated backup."""
    backup = backup_name(path, tag)
    shutil.copy2(path, backup)
    tmp = path.with_name("." + path.name + ".tmp")
    tmp.write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    shutil.copymode(path, tmp)
    os.replace(tmp, path)
    return backup


def placeholder(value: str, table: list[tuple[str, str]]) -> str:
    """Replace the first (longest) matching directory prefix by its placeholder."""
    for prefix, name in table:
        prefix = prefix.rstrip("/")
        if value == prefix or value.startswith(prefix + "/"):
            return name + value[len(prefix):]
    return value


def prefix_table(tree: Path, extra: list[tuple[str, str]] = ()) -> list[tuple[str, str]]:
    """Directory prefixes of this host and their placeholders, longest first."""
    ref = tree.parent if tree.name == SUBDIR else default_paths.ref_dir()
    pairs = list(extra) + [(str(tree / default_paths.CONTAINERS_SUBDIR), "${containers_dir}"),
                           (str(tree / default_paths.PRS_SUBDIR), "${prs_dir}"),
                           (str(tree), "${biotools_dir}"), (str(ref), "${ref_dir}")]
    seen, out = set(), []
    for prefix, name in sorted(pairs, key=lambda p: -len(p[0])):
        if prefix not in seen:
            seen.add(prefix)
            out.append((prefix, name))
    return out


def walk_strings(value, change):
    if isinstance(value, str):
        return change(value)
    if isinstance(value, list):
        return [walk_strings(v, change) for v in value]
    if isinstance(value, dict):
        return {k: walk_strings(v, change) for k, v in value.items()}
    return value


def move_item(src: Path, dst: Path, apply: bool) -> str:
    """Rename when on the same filesystem; else copy (the original stays)."""
    same = os.stat(src).st_dev == os.stat(dst.parent if dst.parent.exists() else nearest(dst)).st_dev
    if not apply:
        return "rename" if same else f"copy {size_text(src)}"
    dst.parent.mkdir(parents=True, exist_ok=True)
    if same:
        os.rename(src, dst)
        return "renamed"
    tmp = dst.with_name("." + dst.name + ".importing")
    if tmp.exists():
        shutil.rmtree(tmp) if tmp.is_dir() and not tmp.is_symlink() else tmp.unlink()
    if src.is_dir() and not src.is_symlink():
        shutil.copytree(src, tmp, symlinks=True, copy_function=shutil.copy2)
    else:
        shutil.copy2(src, tmp, follow_symlinks=False)
    os.rename(tmp, dst)
    return "copied (original kept)"


def nearest(path: Path) -> Path:
    while not path.exists():
        path = path.parent
    return path


def tokenize_nextflow(path: Path, table: list[tuple[str, str]], apply: bool) -> list[str]:
    """Turn host paths in a Nextflow config into @NGS_UI_*@ tokens."""
    tokens = {"${prs_dir}": "@NGS_UI_PRS_DIR@", "${biotools_dir}": "@NGS_UI_BIOTOOLS_DIR@",
              "${ref_dir}": "@NGS_UI_REF_DIR@", "${containers_dir}": "@NGS_UI_BIOTOOLS_DIR@/containers"}
    text = path.read_text(encoding="utf-8")
    new = text
    for prefix, name in table:
        if name in tokens:
            new = re.sub(re.escape(prefix.rstrip("/")) + r"(?=[/'\"\s,;)]|$)", tokens[name], new, flags=re.M)
    left = sorted(set(re.findall(r"/home/[^\s'\",;)]+", new)))
    for rel in re.findall(r"@NGS_UI_PRS_DIR@/([^\s'\",;)]+)", new):
        parts = Path(rel).parts
        if not any(parts[:len(Path(i).parts)] == Path(i).parts for i in PRS_ITEMS):
            left.append(f"@NGS_UI_PRS_DIR@/{rel} (not moved)")
    if new != text:
        say(f"  {path.name}: host paths → @NGS_UI_*@ tokens")
        if apply:
            backup = path.with_name(path.name + ".before-ngs-ui")
            if not backup.exists():
                shutil.copy2(path, backup)
            tmp = path.with_name("." + path.name + ".tmp")
            tmp.write_text(new, encoding="utf-8")
            shutil.copymode(path, tmp)
            os.replace(tmp, path)
    return left


def import_prs(home: Path, source: Path, apply: bool, force: bool) -> int:
    tree = biotools_dir(host_env(home))
    target = tree / default_paths.PRS_SUBDIR
    say(f"PRS resources: {source} → {target}")
    if not tree.is_dir():
        die(f"{tree} does not exist (platform reference of this host)")
    plan = []
    for rel in PRS_ITEMS:
        src, dst = source / rel, target / rel
        if dst.exists():
            say(f"  ok   {rel} (already in the platform reference)")
        elif src.exists() or src.is_symlink():
            plan.append((rel, src, dst))
            say(f"  move {rel}: {move_item(src, dst, apply=False)}")
        else:
            die(f"missing in both places: {rel}")
    lock = (target if (target / PRS_LOCK).exists() else source) / PRS_LOCK
    if hashlib.sha256(lock.read_bytes()).hexdigest() != PRS_LOCK_SHA256:
        die(f"{lock} is not the frozen model lock")

    # data/prs_config.json: every resource must be among the moved items.
    table = prefix_table(tree, [(str(source), "${prs_dir}")])
    path = home / "data" / "prs_config.json"
    try:
        cfg = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        die(f"cannot read {path}")
    unmoved = []

    def change(value: str) -> str:
        new = placeholder(value, table)
        if new.startswith("${prs_dir}/") and value != new:
            rel = Path(new[len("${prs_dir}/"):])
            if not any(rel.parts[:len(Path(i).parts)] == Path(i).parts for i in PRS_ITEMS):
                unmoved.append(value)
        return new
    # The research project itself is no longer used: each case gets its own
    # work directory under the Nextflow work root (prs_paths).
    new_cfg = {key: (value if key in ("project", "raw_work") else walk_strings(value, change))
               for key, value in cfg.items()}
    for key in ("project", "raw_work"):
        if isinstance(cfg.get(key), str) and placeholder(cfg[key], table).startswith("${prs_dir}"):
            new_cfg[key] = "${prs_dir}"
    for key in sorted(new_cfg):
        if new_cfg[key] != cfg.get(key):
            say(f"  data/prs_config.json {key}: {cfg.get(key)} → {new_cfg[key]}")
    for value in unmoved:
        say(f"  ERROR data/prs_config.json names a file that is not moved: {value}")
    if unmoved:
        die("add those files to the platform reference (or fix data/prs_config.json) first; nothing was changed")

    # Nextflow configs: host paths → @NGS_UI_*@ tokens (rendered per host by prs_paths).
    configs = (target if (target / "resources/config").is_dir() else source) / "resources/config"
    left = [] if apply else preview_tokens(configs, table)
    if not apply:
        for item in sorted(set(left)):
            say(f"  WARNING Nextflow config still names {item}")
        say("Preview only. Run again with --apply (PRS jobs must not be running).")
        return 0
    ensure_quiet(force, need_services_stopped=False)
    for rel, src, dst in plan:
        say(f"  {rel}: {move_item(src, dst, apply=True)}")
    (tree / MARKER).touch()
    for item in sorted(set(preview_tokens(target / "resources/config", table, apply=True))):
        say(f"  WARNING Nextflow config still names {item}")
    if new_cfg != cfg:
        say(f"  backup: {write_json(path, new_cfg, 'import-prs')}")
    say(f"Done. NGS-UI no longer reads the research project ({source}).")
    return 0


def preview_tokens(configs: Path, table, apply: bool = False) -> list[str]:
    left: list[str] = []
    if configs.is_dir():
        for path in sorted(configs.iterdir()):
            if path.is_file() and not path.is_symlink() and path.suffix == ".config":
                left += tokenize_nextflow(path, table, apply)
    return left


# ---------------------------------------------------------------- import-containers
def import_containers(home: Path, apply: bool, force: bool) -> int:
    tree = biotools_dir(host_env(home))
    target = tree / default_paths.CONTAINERS_SUBDIR
    say(f"Containers → {target}")
    missing, available = [], set()
    if apply:
        ensure_quiet(force, need_services_stopped=False)
    for name in default_paths.CONTAINER_IMAGES:
        dst = target / name
        src = next((Path(d) / name for d in default_paths.CONTAINER_FALLBACK_DIRS
                    if (Path(d) / name).is_file()), None)
        if src is None:
            if dst.is_file():
                available.add(name)
                say(f"  ok   {name}")
            else:
                missing.append(name)
                say(f"  --   {name}: not found in {', '.join(default_paths.CONTAINER_FALLBACK_DIRS)}")
            continue
        available.add(name)
        st = src.stat()
        if dst.is_file() and dst.stat().st_size == st.st_size and dst.stat().st_mtime_ns == st.st_mtime_ns:
            say(f"  ok   {name}")
            continue
        say(f"  copy {name} {size_text(src)} from {src.parent}")
        if apply:
            target.mkdir(parents=True, exist_ok=True)
            tmp = target / ("." + name + ".tmp")
            shutil.copy2(src, tmp)
            os.replace(tmp, dst)
    path = home / "data" / "somatic_config.json"
    table = prefix_table(tree, [(d, "${containers_dir}") for d in default_paths.CONTAINER_FALLBACK_DIRS])
    new_cfg = cfg = None
    try:
        cfg = json.loads(path.read_text(encoding="utf-8"))
    except FileNotFoundError:
        say("  data/somatic_config.json: not present (Somatic not set up), nothing to rewrite")
    except (OSError, ValueError):
        die(f"cannot read {path}")
    if cfg is not None:
        def change(value: str) -> str:
            if value == "/home:/home":
                return "/home:/home,${binds}"
            new = placeholder(value, table)
            if new.startswith("${containers_dir}/") and Path(new).name not in available:
                return value  # another image: left where it is
            return new
        new_cfg = walk_strings(cfg, change)
        before, after = json_strings_of(cfg), json_strings_of(new_cfg)
        for old, new in sorted({(a, b) for a, b in zip(before, after) if a != b}):
            say(f"  data/somatic_config.json: {old} → {new}")
    if missing:
        say("Missing images are looked up in the old directories until copied.")
    if not apply:
        say("Preview only. Run again with --apply.")
        return 0
    if cfg is not None and new_cfg != cfg:
        say(f"  backup: {write_json(path, new_cfg, 'import-containers')}")
    (tree / MARKER).touch()
    say("Done.")
    return 0


def json_strings_of(data) -> list[str]:
    out: list[str] = []
    walk_strings(data, lambda v: out.append(v) or v)
    return out


# ---------------------------------------------------------------- sync
def snapshot_sqlite(src: Path, dst: Path, apply: bool) -> None:
    if not src.is_file():
        return
    try:
        if dst.is_file() and dst.stat().st_mtime_ns == src.stat().st_mtime_ns \
                and dst.stat().st_size == src.stat().st_size:
            return
    except OSError:
        pass
    say(f"  snapshot {src.name}")
    if not apply:
        return
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_name("." + dst.name + ".tmp")
    tmp.unlink(missing_ok=True)
    source = sqlite3.connect(f"file:{src}?mode=ro", uri=True, timeout=60)
    try:
        target = sqlite3.connect(tmp)
        try:
            source.backup(target)
            target.execute("PRAGMA journal_mode=DELETE")
        finally:
            target.close()
    finally:
        source.close()
    st = src.stat()
    os.utime(tmp, ns=(st.st_atime_ns, st.st_mtime_ns))
    os.replace(tmp, dst)


def sync(source: Path, target: Path, apply: bool, force: bool, init: bool, pull: bool,
         if_idle_home: Path | None = None) -> int:
    try:
        same = source.resolve() == target.resolve()
    except OSError:
        same = False
    if same:
        say(f"{source} is the master itself (this host reads the datalake copy); nothing to sync.")
        return 0
    if if_idle_home is not None:
        me = (host_env(if_idle_home).get("NGS_UI_HOST") or os.environ.get("NGS_UI_HOST") or "dgm").strip()
        busy = other_host_jobs(if_idle_home, me)
        if busy:
            say("Skipped: another host has jobs that read the master; the next run retries.")
            for line in busy:
                say("  " + line)
            return 0
    if not (source / MARKER).exists() and not (source / RECORD).exists():
        die(f"{source} is not an NGS-UI reference tree (no {MARKER})")
    if target.name != SUBDIR or source.name != SUBDIR:
        die(f"both trees must be a directory named {SUBDIR}/ (got {source} and {target})")
    if not (target / MARKER).exists():
        if not init:
            die(f"{target} has no {MARKER}; pass --init for the first copy (files that are "
                f"not in {source} will be deleted from it)")
    if pull:
        ensure_quiet(force, need_services_stopped=False)
    cmd = ["rsync", "-a", "--delete", "--delete-excluded", "--delay-updates", "--itemize-changes",
           "--stats", "-h"]
    cmd += [f"--filter={rule}" for rule in SYNC_FILTERS]
    if not apply:
        cmd.append("--dry-run")
    cmd += [str(source) + "/", str(target) + "/"]
    say(f"{'COPY' if apply else 'PREVIEW'}: {source} → {target}")
    lock = None
    if apply:
        if not target.exists():
            target.mkdir(parents=True)
            os.chmod(target, 0o2775)
        lock = (target / SYNC_LOCK).open("a")
        try:
            fcntl.flock(lock.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError:
            lock.close()
            die(f"another sync into {target} is running")
        (target / MARKER).touch()
    try:
        return _run_sync(cmd, source, target, apply)
    finally:
        if lock is not None:
            lock.close()


def _run_sync(cmd: list[str], source: Path, target: Path, apply: bool) -> int:
    result = subprocess.run(cmd, text=True, capture_output=True, check=False)
    changes = [line for line in result.stdout.splitlines()
               if line[:1] in "<>ch*" and not line.startswith(".d") and not line.endswith(MARKER)]
    for line in changes[:40]:
        say("  " + line)
    if len(changes) > 40:
        say(f"  … {len(changes) - 40} more")
    for line in result.stdout.splitlines():
        if line.startswith(("Number of regular files transferred", "Total transferred file size",
                            "Number of deleted files")):
            say("  " + line)
    if result.returncode not in (0, 24):
        say(result.stderr.strip())
        die(f"rsync failed (exit {result.returncode})")
    for rel in LIVE_SQLITE:
        snapshot_sqlite(source / rel, target / rel, apply)
    say("Done." if apply else "Preview only. Run again with --apply.")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    ap.add_argument("--home", type=Path, default=None, help="NGS_UI_HOME (default: from env or the repo)")
    sub = ap.add_subparsers(dest="command", required=True)
    sub.add_parser("check")
    rel = sub.add_parser("relocate")
    rel.add_argument("--from", dest="source", type=Path)
    rel.add_argument("--to", dest="target", type=Path, help="default: NGS_UI_BIOTOOLS_DIR default")
    rel.add_argument("--rollback", action="store_true")
    rel.add_argument("--apply", action="store_true")
    rel.add_argument("--force", action="store_true", help="skip the service / job check")
    imp = sub.add_parser("import-prs")
    imp.add_argument("--from", dest="source", type=Path, default=Path(PRS_SOURCE))
    imp.add_argument("--apply", action="store_true")
    imp.add_argument("--force", action="store_true", help="skip the job check")
    con = sub.add_parser("import-containers")
    con.add_argument("--apply", action="store_true")
    con.add_argument("--force", action="store_true", help="skip the job check")
    syn = sub.add_parser("sync")
    way = syn.add_mutually_exclusive_group(required=True)
    way.add_argument("--push", action="store_true", help="local tree → datalake master (DGM)")
    way.add_argument("--pull", action="store_true", help="datalake master → local tree (DGX/B200)")
    syn.add_argument("--local", type=Path, help="default: this host's NGS_UI_BIOTOOLS_DIR")
    syn.add_argument("--master", type=Path, help=f"default: <datalake>/pipeline/reference/hg38/{SUBDIR}")
    syn.add_argument("--init", action="store_true", help="first copy into an empty directory")
    syn.add_argument("--apply", action="store_true")
    syn.add_argument("--force", action="store_true", help="pull even while jobs run")
    syn.add_argument("--if-idle", action="store_true",
                     help="push only: skip (exit 0) while another host's jobs read the master")
    args = ap.parse_args()
    home = args.home or default_home()
    if args.home:  # the settings page of that installation
        os.environ["NGS_UI_HOME"] = str(home)
        default_paths.clear_cache()
    if args.command == "check":
        return check(home)
    if args.command == "import-prs":
        return import_prs(home, args.source, args.apply, args.force)
    if args.command == "import-containers":
        return import_containers(home, args.apply, args.force)
    if args.command == "relocate":
        target = args.target or Path(DEFAULT_REF_DIR) / SUBDIR
        if args.rollback:
            return rollback(target, args.apply, args.force)
        if not args.source:
            die("relocate needs --from")
        return relocate(home, args.source, target, args.apply, args.force)
    local = args.local or biotools_dir(host_env(home))
    master = args.master or default_master()
    if args.push:
        return sync(local, master, args.apply, args.force, args.init, pull=False,
                    if_idle_home=home if args.if_idle else None)
    return sync(master, local, args.apply, args.force, args.init, pull=True)


if __name__ == "__main__":
    sys.exit(main())
