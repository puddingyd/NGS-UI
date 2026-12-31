"""On-demand HLA typing of one case from its existing BAM.

HLA-A/B/C: OptiType (the image the tertiary PGx step already uses).
HLA-DRB1/DRB3/4/5/DQA1/DQB1/DPA1/DPB1, and a second look at A/B/C: T1K.
Reads come from the BAM (chr6 HLA region, every chr6 ALT contig and every
HLA-* contig); secondary and tertiary results are never touched, and the
result only feeds the HLA card (not PGx, not reports).

Shared by the web API, the detached worker (``workers/hla_run.py``) and
``scripts/hla/type_bam.py``.
"""
from __future__ import annotations

import csv
import fcntl
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
import time
import uuid
from contextlib import contextmanager
from pathlib import Path
from typing import Callable, Iterable

from .. import config, default_paths
from . import host_paths, job_host, sample_layout, test_types
from .somatic import atomic_json, read_json, validate_sid

SCHEMA = 1
RESULT_NAME = "hla.json"
ACTIVE = {"queued", "running", "cancelling"}
RUN_RE = re.compile(r"^[0-9a-f]{32}$")

OPTITYPE_IMAGE = "optitype_1.3.5.sif"
T1K_VERSION = "1.0.10"
T1K_IMAGE = f"t1k_{T1K_VERSION}.sif"

CLASS_I = ("HLA-A", "HLA-B", "HLA-C")
CLASS_II = ("HLA-DRB1", "HLA-DQA1", "HLA-DQB1", "HLA-DPA1", "HLA-DPB1")
# Not everybody carries these; absence is a normal result.
OPTIONAL = ("HLA-DRB3", "HLA-DRB4", "HLA-DRB5")
REPORTED = CLASS_I + CLASS_II + OPTIONAL

# GRCh38: HLA-F … HLA-DPB1 with margin (the PGx step stops at 33,086,201,
# inside HLA-DPB1).
CHR6_REGION = (29_600_000, 33_200_000)

STEPS = {
    "waiting": "等待執行名額",
    "extract": "取出 HLA 區域的 reads",
    "optitype": "OptiType：HLA-A、B、C",
    "t1k": "T1K：HLA-DR、DQ、DP",
    "publish": "儲存結果",
    "completed": "完成",
    "failed": "失敗",
    "cancelled": "已終止",
}


def signature(path: Path) -> list[int]:
    """Size and mtime only: both hosts see the same BAM under different paths."""
    stat = path.stat()
    return [stat.st_size, stat.st_mtime_ns]


# ---------------------------------------------------------------- resources
def _env_path(name: str) -> Path | None:
    value = (os.environ.get(name) or "").strip()
    return Path(value) if value else None


def optitype_image() -> Path:
    return _env_path("NGS_UI_OPTITYPE_SIF") or default_paths.container(OPTITYPE_IMAGE)


def t1k_image() -> Path:
    return _env_path("NGS_UI_T1K_SIF") or default_paths.container(T1K_IMAGE)


def db_dir() -> Path:
    return _env_path("NGS_UI_HLA_DB_DIR") or default_paths.biotools_dir() / "hla"


def db_fasta() -> Path:
    return db_dir() / "hla_dna_seq.fa"


def db_version() -> str:
    return str(read_json(db_dir() / "manifest.json").get("imgt_release") or "")


def threads() -> int:
    try:
        value = int(os.environ.get("NGS_UI_HLA_THREADS") or 0)
    except ValueError:
        value = 0
    return value if value > 0 else max(1, min(8, os.cpu_count() or 1))


def max_jobs() -> int:
    try:
        return max(1, int(os.environ.get("NGS_UI_HLA_MAX_JOBS") or 1))
    except ValueError:
        return 1


def tools_error() -> str:
    """Why typing cannot run on this host ('' = ready)."""
    missing = []
    if not optitype_image().is_file():
        missing.append(f"OptiType 容器（{OPTITYPE_IMAGE}）")
    if not t1k_image().is_file():
        missing.append(f"T1K 容器（{T1K_IMAGE}）")
    if not db_fasta().is_file():
        missing.append("HLA 資料庫（hla_dna_seq.fa）")
    if not missing:
        return ""
    return f"這台主機（{job_host.current()}）尚未安裝 " + "、".join(missing) + "，請參考 docs/ops/HLA_TYPING.md。"


# ---------------------------------------------------------------- allele names
def two_field(allele: str) -> str:
    """HLA-A*24:02:01:01 → A*24:02 (an expression suffix such as N stays)."""
    text = str(allele or "").strip().removeprefix("HLA-")
    gene, star, fields = text.partition("*")
    if not star:
        return text
    match = re.fullmatch(r"([0-9:]+)([A-Z]?)", fields)
    if not match:
        return text
    parts = match.group(1).split(":")
    # A suffix on a longer name (…:02L) belongs to that exact allele only.
    return f"{gene}*{':'.join(parts[:2])}{match.group(2) if match.group(2) == 'N' or len(parts) <= 2 else ''}"


def _names(values: Iterable[str]) -> list[str]:
    return list(dict.fromkeys(two_field(v) for v in values if v))


def parse_optitype(path: Path) -> dict:
    """{'genes': {HLA-A: [A*24:02, A*11:01]}, 'reads': int, 'objective': float}."""
    with path.open(encoding="utf-8", newline="") as handle:
        row = next(csv.DictReader(handle, delimiter="\t"), None)
    if not row:
        return {"genes": {}, "reads": 0, "objective": None}
    genes = {}
    for gene in "ABC":
        alleles = [two_field(row.get(f"{gene}{i}") or "") for i in (1, 2)]
        genes[f"HLA-{gene}"] = [a for a in alleles if a]

    def number(key):
        try:
            return float(row.get(key) or 0)
        except ValueError:
            return 0.0
    return {"genes": genes, "reads": int(number("Reads")), "objective": number("Objective")}


def parse_t1k(path: Path) -> dict[str, list[dict]]:
    """T1K genotype table → {gene: [allele, …]}, leaving out quality ≤ 0."""
    out: dict[str, list[dict]] = {}
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            f = line.rstrip("\n").split("\t")
            if len(f) < 8 or not f[0].startswith("HLA-"):
                continue
            alleles = []
            for name, abundance, quality in (f[2:5], f[5:8]):
                try:
                    q, depth = int(float(quality)), float(abundance)
                except ValueError:
                    continue
                if name in ("", ".") or q <= 0:
                    continue
                full = [n for n in name.split(",") if n]
                short = _names(full)
                alleles.append({"allele": short[0], "also": short[1:], "full": full[:20],
                                "quality": q, "depth": round(depth, 1)})
            out[f[0]] = alleles
    return out


def _same(a: Iterable[str], b: Iterable[str]) -> bool:
    """Same alleles; one tool naming a homozygote twice is not a difference."""
    return set(a) == set(b)


def _agree(alleles: list[dict], check: list[dict]) -> bool:
    """OptiType against T1K, whose allele may stand for several it cannot
    tell apart (`also`)."""
    mine = {a["allele"] for a in alleles}
    groups = [{a["allele"], *a["also"]} for a in check]
    return all(any(m in g for g in groups) for m in mine) and all(g & mine for g in groups)


def build_genes(optitype: dict, t1k: dict[str, list[dict]]) -> list[dict]:
    rows = []
    for gene in REPORTED:
        second = sorted(t1k.get(gene) or [], key=lambda a: a["allele"])
        if gene in CLASS_I:
            alleles = [{"allele": a, "also": [], "full": []}
                       for a in sorted((optitype.get("genes") or {}).get(gene, []))]
            row = {"gene": gene, "tool": "OptiType", "alleles": alleles,
                   "check": {"tool": "T1K", "alleles": second,
                             "same": _agree(alleles, second) if alleles and second else None}}
        else:
            if gene in OPTIONAL and not second:
                continue
            row = {"gene": gene, "tool": "T1K", "alleles": second}
        # One DRB3/4/5 allele is the usual finding (one of the two haplotypes).
        count = len(row["alleles"])
        row["status"] = ("no_call" if not count else
                         "single" if count == 1 and gene not in OPTIONAL else "called")
        rows.append(row)
    return rows


# ---------------------------------------------------------------- typing
def regions(header: str) -> list[tuple[str, int, int]]:
    """BED intervals to read, from a BAM header."""
    out = []
    for line in header.splitlines():
        if not line.startswith("@SQ"):
            continue
        tags = dict(f.split(":", 1) for f in line.split("\t")[1:] if ":" in f)
        name, length = tags.get("SN", ""), int(tags.get("LN") or 0)
        if name in ("chr6", "6"):
            if length != 170_805_979:
                raise ValueError("BAM 不是 GRCh38（chr6 長度不符），無法做 HLA 分型")
            out.append((name, *CHR6_REGION))
        elif name.startswith("HLA-") or re.fullmatch(r"chr6_\w+_alt", name):
            out.append((name, 0, length))
    if not any(name in ("chr6", "6") for name, _, _ in out):
        raise ValueError("BAM header 沒有 chr6")
    return out


def container(image: Path, binds: Iterable[Path], script: str) -> list[str]:
    """Argument list running a bash script inside an image, isolated from the
    host environment (OptiType reads every environment variable)."""
    command = ["apptainer", "exec", "--cleanenv", "--no-home"]
    dirs = sorted({str(Path(p)) for p in binds})
    for d in dirs:
        if not any(d != k and d.startswith(k.rstrip("/") + "/") for k in dirs):
            command += ["--bind", d]
    return command + [str(image), "bash", "-c", "set -euo pipefail\n" + script]


def _q(path) -> str:
    return shlex.quote(str(path))


def type_bam(bam: Path, work: Path, *, wgs: bool,
             run: Callable[[list[str]], None], step: Callable[[str], None]) -> dict:
    """Type one BAM. `run(argv)` executes a command (raising on failure);
    `step(name)` reports progress. Everything is written below `work`."""
    work.mkdir(parents=True, exist_ok=True)
    bam = Path(bam)
    # An index symlink or the BAM itself may point outside its folder.
    binds = {bam.parent, bam.resolve().parent, work}
    n = threads()
    header, bed = work / "header.sam", work / "regions.bed"
    r1, r2, single = (work / name for name in ("R1.fastq", "R2.fastq", "single.fastq"))

    step("extract")
    run(container(optitype_image(), binds, f"samtools view -H {_q(bam)} > {_q(header)}"))
    bed.write_text("".join(f"{c}\t{s}\t{e}\n" for c, s, e in regions(header.read_text(encoding="utf-8", errors="replace"))),
                   encoding="utf-8")
    # -N: /1 and /2 on read names (OptiType reads both files as single-end).
    # Duplicate-marked reads are kept, as in the PGx step.
    run(container(optitype_image(), binds, f"""
samtools view -@ {n} -u -M -L {_q(bed)} {_q(bam)} \\
  | samtools collate -@ {n} -u -O - {_q(work / 'collate')} \\
  | samtools fastq -@ {n} -N -0 /dev/null -1 {_q(r1)} -2 {_q(r2)} -s {_q(single)} -
"""))
    pairs = _fastq_records(r1)
    singles = _fastq_records(single)
    if not pairs:
        raise RuntimeError("BAM 的 HLA 區域沒有成對的 reads，無法分型")

    step("optitype")
    out = work / "optitype"
    shutil.rmtree(out, ignore_errors=True)
    fished = work / "hla_class1.fastq"
    # razers3 writes its settings below $HOME, which does not exist with --no-home.
    run(container(optitype_image(), binds, f"""
cd {_q(work)}
export HOME={_q(work)} TMPDIR={_q(work)}
REF=$(dirname "$(readlink -f "$(command -v OptiTypePipeline.py)")")/data/hla_reference_dna.fasta
[ -f "$REF" ] || REF=$(find /opt /usr -name hla_reference_dna.fasta 2>/dev/null | head -1 || true)
[ -n "$REF" ] || {{ echo "OptiType reference not found in the image" >&2; exit 1; }}
cat {_q(r1)} {_q(r2)} {_q(single)} > all.fastq
razers3 --percent-identity 90 --max-hits 1 --distance-range 0 --thread-count {n} --output class1.bam "$REF" all.fastq
rm all.fastq
samtools bam2fq class1.bam > {_q(fished)}
"""))
    class1 = _fastq_records(fished)
    optitype = {"genes": {}, "reads": 0, "objective": None}
    if class1:
        run(container(optitype_image(), binds, f"""
cd {_q(work)}
export HOME={_q(work)} TMPDIR={_q(work)}
OptiTypePipeline.py --input {_q(fished)} --dna --outdir {_q(out)} --prefix typing
"""))
        optitype = parse_optitype(next(out.rglob("*_result.tsv")))

    step("t1k")
    t1k_out = work / "t1k"
    shutil.rmtree(t1k_out, ignore_errors=True)
    t1k_out.mkdir()
    run(container(t1k_image(), binds | {db_dir(), db_dir().resolve()}, f"""
cd {_q(work)}
run-t1k -1 {_q(r1)} -2 {_q(r2)} -f {_q(db_fasta())} --preset {'hla-wgs' if wgs else 'hla'} \\
  -t {n} -o typing --od {_q(t1k_out)} --skipPostAnalysis
"""))
    table = t1k_out / "typing_genotype.tsv"
    if not table.is_file():
        raise RuntimeError("T1K 沒有產生結果檔")
    t1k = parse_t1k(table)
    return {
        "schema": SCHEMA,
        "genes": build_genes(optitype, t1k),
        "other_genes": {g: a for g, a in t1k.items() if g not in REPORTED and a},
        "reads": {"pairs": pairs, "singles": singles, "class1": class1, "optitype": optitype["reads"]},
        "tools": {"OptiType": "1.3.5", "T1K": T1K_VERSION, "preset": "hla-wgs" if wgs else "hla",
                  "imgt": db_version()},
        "bam_path": str(bam),
        "bam_signature": signature(bam),
    }


def _fastq_records(path: Path) -> int:
    count = 0
    try:
        with path.open("rb") as handle:
            while chunk := handle.read(1 << 22):
                count += chunk.count(b"\n")
    except FileNotFoundError:
        return 0
    return count // 4


# ---------------------------------------------------------------- jobs
def job_root() -> Path:
    return config.DATA_ROOT / "jobs" / "hla"


def job_dir(run_id: str) -> Path:
    if not RUN_RE.fullmatch(run_id):
        raise ValueError("Invalid run ID")
    return job_root() / run_id


def _pointer(sid: str) -> Path:
    return job_root() / "_latest" / f"{validate_sid(sid)}.json"


def read_job(run_id: str) -> dict:
    path = job_dir(run_id) / "state.json"
    job = read_json(path)
    if (job.get("status") in ACTIVE and not job_host.foreign(job)
            and time.time() - job.get("updated", 0) > 30):
        try:
            if not job.get("pid"):
                raise ProcessLookupError()
            os.kill(job["pid"], 0)
        except ProcessLookupError:
            fresh = read_json(path)     # it may have finished meanwhile
            if fresh.get("status") not in ACTIVE:
                return fresh
            job.update(status="failed", step="failed", error="分析程式已停止，請重新執行；原有結果不受影響")
            atomic_json(path, job)
        except PermissionError:
            pass
    return job


def latest_job(sid: str) -> dict:
    run_id = str(read_json(_pointer(sid)).get("run_id") or "")
    if not RUN_RE.fullmatch(run_id):
        return {}
    job = read_job(run_id)
    return job if job.get("sample_id") == sid else {}


def is_active(sid: str) -> bool:
    try:
        return latest_job(sid).get("status") in ACTIVE
    except ValueError:
        return False


@contextmanager
def submission_lock():
    job_root().mkdir(parents=True, exist_ok=True)
    with (job_root() / ".submit.lock").open("a") as handle:
        fcntl.flock(handle, fcntl.LOCK_EX)
        yield


def case_test_type(sid: str) -> str:
    meta = read_json(sample_layout.state_file(sid, "sample_metadata.json"))
    return test_types.normalize_test_type(
        meta.get("test_type") or "", sample_id=str(meta.get("lis_id") or meta.get("sample_id") or sid),
        default="WES")


def case_bam(sid: str) -> Path | None:
    """The BAM next to the VCF the case was annotated from (a sample may have
    several secondary runs); otherwise the one the IGV viewer finds."""
    data = sample_layout._pipeline_source(sid)
    vcf, source = str(data.get("source_vcf_path") or ""), str(data.get("source_sample_id") or "")
    if vcf and source and "/" not in source:
        run = Path(host_paths.localize(vcf)).parent.parent
        for bam in (run / "02_alignment" / f"{source}.aligned.sorted.bam", run / "bam" / f"{source}.bam"):
            if bam.is_file() and (Path(f"{bam}.bai").is_file() or bam.with_suffix(".bai").is_file()):
                return bam
    from . import somatic
    hits = somatic.sample_bams(sid)
    return Path(hits[0]["path"]) if hits else None


def start(sid: str, username: str = "") -> dict:
    validate_sid(sid)
    meta = read_json(sample_layout.state_file(sid, "sample_metadata.json"))
    if not meta:
        raise ValueError("請先載入個案")
    if (meta.get("genome_build") or "hg38").lower() not in {"hg38", "grch38"}:
        raise ValueError("HLA 分型僅支援 GRCh38 個案")
    problem = tools_error()
    if problem:
        raise ValueError(problem)
    bam = case_bam(sid)
    if bam is None:
        raise ValueError("找不到這個個案的 BAM（或沒有 index），無法補跑 HLA")
    with submission_lock():
        if is_active(sid):
            raise ValueError("這個個案的 HLA 分析已在執行中")
        run_id = uuid.uuid4().hex
        directory = job_dir(run_id)
        now = time.time()
        record = job_host.stamp({
            "run_id": run_id, "sample_id": sid, "status": "queued", "step": "waiting",
            "created": now, "updated": now, "requested_by": username,
            "test_type": case_test_type(sid), "bam_path": str(bam),
            "source_vcf_path": source_vcf(sid),
        })
        directory.mkdir()
        atomic_json(directory / "state.json", record)
        _pointer(sid).parent.mkdir(parents=True, exist_ok=True)
        atomic_json(_pointer(sid), {"run_id": run_id})
        env = dict(default_paths.job_env(), PYTHONPATH=str(config.REPO_ROOT / "backend"))
        try:
            with (directory / "log.txt").open("a") as log:
                subprocess.Popen([sys.executable, "-m", "app.workers.hla_run", run_id],
                                 cwd=config.REPO_ROOT, env=env, stdout=log, stderr=subprocess.STDOUT,
                                 start_new_session=True)
        except Exception as exc:
            record.update(status="failed", step="failed", error=str(exc))
            atomic_json(directory / "state.json", record)
            raise
    return record


def request_cancel(sid: str, run_id: str) -> None:
    """Works across hosts: the worker watches for this file."""
    (job_dir(run_id) / "cancel").touch()


def forget(sid: str) -> None:
    """Remove a deleted case's job folders (its result goes with its 08 folder)."""
    try:
        pointer = _pointer(sid)
    except ValueError:
        return
    for path in job_root().glob("*/state.json"):
        if RUN_RE.fullmatch(path.parent.name):
            job = read_json(path)
            if job.get("sample_id") == sid and job.get("status") not in ACTIVE:
                shutil.rmtree(path.parent, ignore_errors=True)
    pointer.unlink(missing_ok=True)


@contextmanager
def slot(check: Callable[[], None]):
    """Hold one of this host's typing slots, waiting for a free one."""
    root = job_root()
    root.mkdir(parents=True, exist_ok=True)
    while True:
        for index in range(max_jobs()):
            handle = (root / f".slot.{job_host.current()}.{index}.lock").open("a")
            try:
                fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                handle.close()
                continue
            try:
                yield
            finally:
                handle.close()
            return
        check()
        time.sleep(2)


# ---------------------------------------------------------------- results
def source_vcf(sid: str) -> str:
    data = sample_layout._pipeline_source(sid)
    return host_paths.canonical(str(data.get("source_vcf_path") or "")) if data else ""


def publish(sid: str, result: dict) -> Path:
    target = sample_layout.state_file(sid, RESULT_NAME, for_write=True)
    if not target.parent.is_dir():
        raise RuntimeError("個案資料夾已不存在，結果沒有儲存")
    atomic_json(target, result)
    return target


def load_result(sid: str) -> dict:
    result = read_json(sample_layout.state_file(sid, RESULT_NAME))
    return result if result.get("schema") == SCHEMA and result.get("genes") else {}


def pgx_alleles(sid: str) -> dict[str, list[str]]:
    """HLA-A/B already typed by the tertiary PGx step."""
    path = sample_layout._pipeline_artifact(sid, "07_pgx", ".optitype.tsv", "*.optitype.tsv")
    out = {}
    try:
        with path.open(encoding="utf-8-sig", newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                gene = "HLA-" + str(row.get("GENE") or "").strip().removeprefix("HLA-")
                alleles = []
                for key in ("ALLELE_1", "ALLELE_2"):
                    value = str(row.get(key) or "").strip()
                    if not value or value in (".", "NA", "None", "nan"):
                        continue
                    value = value.removeprefix("HLA-")
                    alleles.append(two_field(value if "*" in value.split(":")[0] and not value.startswith("*")
                                             else f"{gene[4:]}*{value.lstrip('*')}"))
                if gene in CLASS_I and alleles:
                    out[gene] = alleles
    except OSError:
        return {}
    return out


def stale_reason(sid: str, result: dict) -> str:
    """The BAM (or the secondary run behind the case) changed after typing."""
    now = source_vcf(sid)
    if result.get("source_vcf_path") and now and result["source_vcf_path"] != now:
        return "三級分析已改用另一份二級資料，建議重新執行 HLA"
    path = Path(host_paths.localize(str(result.get("bam_path") or "")))
    try:
        if result.get("bam_signature") and list(signature(path)) != list(result["bam_signature"]):
            return "BAM 已更新，建議重新執行 HLA"
    except OSError:
        pass        # BAM archived or not mounted here: nothing to compare
    return ""


def status(sid: str) -> dict:
    result = load_result(sid)
    pgx = pgx_alleles(sid)
    job = latest_job(sid)
    if result and job.get("status") == "completed":
        job = {}
    if job:
        job = {k: job.get(k) for k in ("run_id", "status", "step", "error", "created", "updated",
                                       "requested_by", "host", "started")}
        job["step_label"] = STEPS.get(job["step"], job["step"])
        job["cancel_requested"] = (job_dir(job["run_id"]) / "cancel").exists()
    reason = tools_error()
    if not reason and not result and job.get("status") not in ACTIVE and case_bam(sid) is None:
        reason = "找不到這個個案的 BAM（或沒有 index），無法補跑 HLA。"
    differences = []
    for row in result.get("genes") or []:
        mine = [a["allele"] for a in row["alleles"]]
        theirs = pgx.get(row["gene"]) or []
        if mine and theirs and not _same(mine, theirs):
            differences.append({"gene": row["gene"], "hla": mine, "pgx": theirs})
    return {
        "result": result or None,
        "partial": [{"gene": g, "alleles": pgx[g]} for g in CLASS_I if g in pgx] if not result else [],
        "pgx_differences": differences,
        "stale": stale_reason(sid, result) if result else "",
        "job": job or None,
        "can_run": not reason,
        "reason": reason,
    }
