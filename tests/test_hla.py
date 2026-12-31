"""HLA card backend (v10.160): parsing, job lifecycle and API, with stand-in
tools; the containers' own commands run through a fake `apptainer`."""
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import pytest
from fastapi import FastAPI
from fastapi.testclient import TestClient

from app import config
from app.auth import current_user
from app.routers import hla as router
from app.services import dragen_jobs, hla, job_host, patient_store, sample_layout
from app.services.somatic import atomic_json
from app.workers import hla_run

SID = "26WE9001-nckuh"
OPTITYPE = ("\tA1\tA2\tB1\tB2\tC1\tC2\tReads\tObjective\n"
            "0\tA*11:01\tA*02:01\tB*58:01\tB*58:01\tC*03:02\tC*07:02\t708.0\t690.1\n")
T1K = "\n".join((
    "HLA-A\t2\tHLA-A*02:01:01\t29.0\t19\tHLA-A*11:01:01\t31.4\t21\t",
    "HLA-B\t1\tHLA-B*58:01:01\t60\t40\t.\t0\t-1\t",
    "HLA-C\t2\tHLA-C*03:02:01\t30\t20\tHLA-C*07:01:01\t30\t20\t",
    "HLA-DRB1\t2\tHLA-DRB1*04:05:01\t20\t12\tHLA-DRB1*15:01:01\t20\t14\t",
    "HLA-DQA1\t2\tHLA-DQA1*01:02:01\t20\t21\tHLA-DQA1*03:03:01,HLA-DQA1*03:09\t20\t19\t",
    "HLA-DQB1\t1\tHLA-DQB1*04:01:01\t20\t0\t.\t0\t-1\t",
    "HLA-DPB1\t1\tHLA-DPB1*05:01:01\t20\t38\t.\t0\t-1\t",
    "HLA-DRB4\t1\tHLA-DRB4*01:03:01\t20\t15\t.\t0\t-1\t",
    "HLA-DRB3\t0\t.\t0\t-1\t.\t0\t-1\t",
)) + "\n"
HEADER = ("@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:248956422\n@SQ\tSN:chr6\tLN:170805979\n"
          "@SQ\tSN:chr6_GL000250v2_alt\tLN:4672374\n@SQ\tSN:chr7_KI270803v1_alt\tLN:1111570\n"
          "@SQ\tSN:HLA-A*01:01:01:01\tLN:3503\n")

FAKES = {
    "apptainer": '#!/usr/bin/env bash\nwhile [ "$1" != bash ]; do shift; done\nexec "$@"\n',
    "samtools": ('#!/usr/bin/env bash\ncase "$1 $2" in\n'
                 '"view -H") cat "$FAKE/header.sam";;\n'
                 'fastq*) while [ $# -gt 0 ]; do case $1 in -1|-2) printf "@r/1\\nACGT\\n+\\nIIII\\n" > "$2"; shift;;'
                 ' -s) : > "$2"; shift;; esac; shift; done; cat > /dev/null;;\n'
                 'bam2fq*) printf "@r\\nACGT\\n+\\nIIII\\n";;\n*) cat < /dev/null;;\nesac\n'),
    "razers3": '#!/usr/bin/env bash\nwhile [ "$1" != --output ]; do shift; done; : > "$2"\n',
    "OptiTypePipeline.py": ('#!/usr/bin/env bash\nwhile [ "$1" != --outdir ]; do shift; done\n'
                            'mkdir -p "$2/d"; cp "$FAKE/optitype.tsv" "$2/d/typing_result.tsv"\n'),
    "run-t1k": ('#!/usr/bin/env bash\necho "$@" > "$FAKE/t1k.args"\n[ -e "$FAKE/t1k.fail" ] && exit 3\n'
                '[ -e "$FAKE/t1k.wait" ] && sleep 60\n'
                'while [ "$1" != --od ]; do shift; done\ncp "$FAKE/t1k.tsv" "$2/typing_genotype.tsv"\n'),
}


@pytest.fixture
def case(tmp_path, monkeypatch):
    fake = tmp_path / "fake"
    (fake / "data").mkdir(parents=True)
    for name, text in FAKES.items():
        (fake / name).write_text(text)
        (fake / name).chmod(0o755)
    (fake / "data" / "hla_reference_dna.fasta").write_text(">x\nA\n")
    for name, text in (("header.sam", HEADER), ("optitype.tsv", OPTITYPE), ("t1k.tsv", T1K)):
        (fake / name).write_text(text)
    monkeypatch.setenv("FAKE", str(fake))
    monkeypatch.setenv("PATH", f"{fake}:{os.environ['PATH']}")
    tools = tmp_path / "tools"
    (tools / "hla").mkdir(parents=True)
    for name in ("optitype.sif", "t1k.sif", "hla/hla_dna_seq.fa"):
        (tools / name).write_text("x")
    (tools / "hla" / "manifest.json").write_text('{"imgt_release": "3.65.0"}')
    monkeypatch.setenv("NGS_UI_OPTITYPE_SIF", str(tools / "optitype.sif"))
    monkeypatch.setenv("NGS_UI_T1K_SIF", str(tools / "t1k.sif"))
    monkeypatch.setenv("NGS_UI_HLA_DB_DIR", str(tools / "hla"))
    # The detached worker reads the same places from its environment.
    monkeypatch.setenv("NGS_UI_DATA_ROOT", str(tmp_path / "data"))
    monkeypatch.setenv("NGS_UI_TERTIARY_ROOT", str(tmp_path / "tertiary"))
    monkeypatch.setenv("NGS_UI_HOME", str(tmp_path / "home"))
    monkeypatch.setattr(config, "DATA_ROOT", tmp_path / "data")
    monkeypatch.setattr(config, "TERTIARY_OUTPUT_ROOT", tmp_path / "tertiary")
    monkeypatch.setattr(config, "PIPELINE_OUT_ROOT", tmp_path / "tertiary")
    run = tmp_path / "run"
    bam = run / "02_alignment" / "26WE9001.aligned.sorted.bam"
    bam.parent.mkdir(parents=True)
    bam.write_text("bam")
    Path(f"{bam}.bai").write_text("bai")
    state = tmp_path / "tertiary" / SID / "08_postprocessing"
    state.mkdir(parents=True)
    atomic_json(state / f"{SID}.layout.json", {"version": 3})
    atomic_json(state / f"{SID}.sample_metadata.json", {"lis_id": SID, "test_type": "WES", "genome_build": "hg38"})
    atomic_json(state / f"{SID}.pipeline_source.json",
                {"source_sample_id": "26WE9001", "source_vcf_path": str(run / "04_snv_indel" / "x.vcf.gz")})
    (tmp_path / "data").mkdir()
    return {"tmp": tmp_path, "fake": fake, "state": state, "bam": bam}


def finish(sid=SID, seconds=30):
    end = time.time() + seconds
    while time.time() < end:
        job = hla.latest_job(sid)
        if job.get("status") not in hla.ACTIVE:
            return job
        time.sleep(0.1)
    raise AssertionError(f"still {job}")


def genes(status):
    return {r["gene"]: r for r in status["result"]["genes"]}


# ---------------------------------------------------------------- parsing
@pytest.mark.parametrize("name,short", [
    ("HLA-A*24:02:01:01", "A*24:02"), ("HLA-A*24:09N", "A*24:09N"), ("HLA-A*24:02:01:02L", "A*24:02"),
    ("HLA-B*15:01:01:02N", "B*15:01N"), ("DRB1*04:05", "DRB1*04:05"), ("", ""), ("odd", "odd")])
def test_two_field(name, short):
    assert hla.two_field(name) == short


def test_parse_and_rows(tmp_path):
    a, b = tmp_path / "a.tsv", tmp_path / "b.tsv"
    a.write_text(OPTITYPE)
    b.write_text(T1K)
    rows = {r["gene"]: r for r in hla.build_genes(hla.parse_optitype(a), hla.parse_t1k(b))}
    names = lambda gene: [x["allele"] for x in rows[gene]["alleles"]]
    assert names("HLA-A") == ["A*02:01", "A*11:01"] and rows["HLA-A"]["check"]["same"] is True
    # OptiType names a homozygote twice, T1K once: the same result.
    assert names("HLA-B") == ["B*58:01", "B*58:01"] and rows["HLA-B"]["check"]["same"] is True
    assert rows["HLA-C"]["check"]["same"] is False
    assert rows["HLA-DQA1"]["alleles"][1]["also"] == ["DQA1*03:09"]
    assert rows["HLA-DQB1"]["status"] == "no_call"          # quality 0
    assert rows["HLA-DPA1"]["status"] == "no_call"          # not in the table at all
    assert rows["HLA-DPB1"]["status"] == "single"
    assert rows["HLA-DRB4"]["status"] == "called"
    assert "HLA-DRB3" not in rows and "HLA-DRB5" not in rows


def test_t1k_ambiguity_is_not_a_difference():
    mine = [{"allele": "A*02:01"}, {"allele": "A*11:01"}]
    assert hla._agree(mine, [{"allele": "A*02:09", "also": ["A*02:01"]}, {"allele": "A*11:01", "also": []}])
    assert not hla._agree(mine, [{"allele": "A*02:01", "also": []}])


def test_regions():
    found = hla.regions(HEADER)
    assert [r[0] for r in found] == ["chr6", "chr6_GL000250v2_alt", "HLA-A*01:01:01:01"]
    assert found[0][1:] == hla.CHR6_REGION
    with pytest.raises(ValueError, match="GRCh38"):
        hla.regions("@SQ\tSN:chr6\tLN:171115067\n")
    with pytest.raises(ValueError, match="chr6"):
        hla.regions("@SQ\tSN:chr1\tLN:1\n")


# ---------------------------------------------------------------- job
def test_run_end_to_end(case):
    before = hla.status(SID)
    assert before["can_run"] and before["result"] is None and before["job"] is None
    hla.start(SID, "tester")
    with pytest.raises(ValueError, match="已在執行中"):
        hla.start(SID, "tester")
    job = finish()
    log = (hla.job_dir(job["run_id"]) / "log.txt").read_text()
    assert job["status"] == "completed", log
    status = hla.status(SID)
    assert status["job"]["run_id"] == job["run_id"] and status["stale"] == "" and status["pgx_differences"] == []
    assert genes(status)["HLA-DRB1"]["alleles"][0]["allele"] == "DRB1*04:05"
    result = status["result"]
    assert result["tools"]["imgt"] == "3.65.0" and result["requested_by"] == "tester"
    assert result["bam_path"] == str(case["bam"]) and result["test_type"] == "WES"
    assert "--preset hla " in (case["fake"] / "t1k.args").read_text()
    assert not (hla.job_dir(job["run_id"]) / "work").exists()
    assert (case["state"] / f"{SID}.hla.json").is_file()
    # A tertiary rerun replaces only the files it manages.
    assert "hla.json" not in dragen_jobs_managed()

    # Changed BAM, then a different secondary run.
    os.utime(case["bam"], (1, 1))
    assert "BAM 已更新" in hla.status(SID)["stale"]
    atomic_json(case["state"] / f"{SID}.pipeline_source.json",
                {"source_sample_id": "26WE9001", "source_vcf_path": "/other/run/04_snv_indel/x.vcf.gz"})
    assert "另一份二級資料" in hla.status(SID)["stale"]


def dragen_jobs_managed():
    from app.workers import dragen_run
    return " ".join(dragen_run.MANAGED_POSTPROCESSING_NAMES)


def test_failure_keeps_previous_result_and_can_rerun(case):
    hla.start(SID)
    assert finish()["status"] == "completed"
    (case["fake"] / "t1k.fail").touch()
    hla.start(SID)
    assert finish()["status"] == "failed"
    status = hla.status(SID)
    assert status["result"] and status["can_run"]
    assert "T1K" in status["job"]["error"] and "代碼 3" in status["job"]["error"]
    (case["fake"] / "t1k.fail").unlink()
    hla.start(SID)
    assert finish()["status"] == "completed"


def test_cancel_stops_the_tool(case):
    (case["fake"] / "t1k.wait").touch()
    hla.start(SID)
    end = time.time() + 20
    while hla.latest_job(SID)["step"] != "t1k" and time.time() < end:
        time.sleep(0.1)
    job = hla.latest_job(SID)
    for blocked in (lambda: dragen_jobs._delete_pipeline_output(SID), lambda: patient_store._delete(SID)):
        with pytest.raises(RuntimeError, match="HLA"):
            blocked()
    hla.request_cancel(SID, job["run_id"])
    assert finish(seconds=10)["status"] == "cancelled"
    assert not subprocess.run(["pgrep", "-f", f"typing --od {hla.job_dir(job['run_id'])}"],
                              capture_output=True).stdout
    status = hla.status(SID)
    assert status["result"] is None and status["can_run"] and status["job"]["status"] == "cancelled"
    hla.forget(SID)
    assert hla.latest_job(SID) == {} and not hla.job_dir(job["run_id"]).exists()


def test_waits_for_a_free_slot(case, monkeypatch):
    with hla.slot(lambda: None):
        hla.start(SID)
        time.sleep(1.5)
        assert hla.latest_job(SID)["step"] == "waiting"
    assert finish()["status"] == "completed"


def test_dead_worker_is_failed_but_other_host_is_not(case, monkeypatch):
    run_id = "b" * 32
    record = job_host.stamp({"run_id": run_id, "sample_id": SID, "status": "running", "step": "t1k",
                             "pid": 2 ** 22 + 1, "updated": time.time() - 60})
    hla.job_dir(run_id).mkdir(parents=True)
    atomic_json(hla.job_dir(run_id) / "state.json", dict(record, host="elsewhere"))
    hla._pointer(SID).parent.mkdir(parents=True)
    atomic_json(hla._pointer(SID), {"run_id": run_id})
    assert hla.latest_job(SID)["status"] == "running"
    atomic_json(hla.job_dir(run_id) / "state.json", record)
    assert hla.latest_job(SID)["status"] == "failed"


def test_not_grch38_bam(case):
    (case["fake"] / "header.sam").write_text("@SQ\tSN:chr6\tLN:171115067\n")
    hla.start(SID)
    assert "GRCh38" in finish()["error"]


# ---------------------------------------------------------------- status
def test_pgx_partial_and_difference(case):
    folder = case["tmp"] / "tertiary" / SID / "07_pgx"
    folder.mkdir()
    (folder / "26WE9001.optitype.tsv").write_text(
        "SAMPLE_ID\tGENE\tALLELE_1\tALLELE_2\n26WE9001\tHLA-A\tA*02:01\tA*11:01\n26WE9001\tHLA-B\t*58:01\t*40:01\n")
    status = hla.status(SID)
    assert status["partial"] == [{"gene": "HLA-A", "alleles": ["A*02:01", "A*11:01"]},
                                 {"gene": "HLA-B", "alleles": ["B*58:01", "B*40:01"]}]
    hla.start(SID)
    finish()
    status = hla.status(SID)
    assert status["partial"] == []
    assert [d["gene"] for d in status["pgx_differences"]] == ["HLA-B"]


def test_missing_bam_and_missing_tools(case, monkeypatch):
    monkeypatch.setattr("app.services.somatic.sample_bams", lambda sid: [])
    Path(f"{case['bam']}.bai").unlink()
    status = hla.status(SID)
    assert not status["can_run"] and "找不到這個個案的 BAM" in status["reason"]
    with pytest.raises(ValueError, match="BAM"):
        hla.start(SID)
    monkeypatch.setenv("NGS_UI_T1K_SIF", "/nope.sif")
    assert "T1K" in hla.status(SID)["reason"]
    with pytest.raises(ValueError, match="T1K"):
        hla.start(SID)
    assert not list(hla.job_root().glob("*/state.json"))


def test_wgs_preset(case):
    atomic_json(case["state"] / f"{SID}.sample_metadata.json", {"lis_id": SID, "test_type": "WGS"})
    hla.start(SID)
    assert finish()["status"] == "completed"
    assert "--preset hla-wgs" in (case["fake"] / "t1k.args").read_text()


# ---------------------------------------------------------------- API
def test_api(case):
    app = FastAPI()
    app.include_router(router.router)
    anonymous = TestClient(app)
    url = f"/api/samples/{SID}/hla"
    with pytest.raises(AssertionError):      # no session middleware: login is required
        anonymous.get(url)
    user = {"username": "tester", "role": "user"}
    app.dependency_overrides[current_user] = lambda: user
    client = TestClient(app)
    assert client.get(url).json()["can_run"] is True
    (case["fake"] / "t1k.wait").touch()
    job = client.post(url + "/jobs").json()["job"]
    assert job["status"] in hla.ACTIVE and job["requested_by"] == "tester"
    assert client.post(url + "/jobs").status_code == 400
    end = time.time() + 20
    while hla.latest_job(SID)["step"] != "t1k" and time.time() < end:
        time.sleep(0.1)
    cancel = f"{url}/jobs/{job['run_id']}/cancel"
    user["username"] = "other"
    assert client.post(cancel).status_code == 403
    user["role"] = "admin"
    assert client.post(cancel).json()["job"]["cancel_requested"] is True
    assert finish()["status"] == "cancelled"
    assert client.post(cancel).status_code == 409
    assert "[hla]" in client.get(f"{url}/jobs/{job['run_id']}/log").json()["log"]
    assert client.get(f"{url}/jobs/{'c' * 32}/log").status_code == 404
    assert client.get(f"{url}/jobs/bad/log").status_code == 400


# ---------------------------------------------------------------- scripts
def test_install_script_without_arguments_writes_nothing(tmp_path):
    env = dict(os.environ, NGS_UI_REF_DIR=str(tmp_path), NGS_UI_HOME=str(tmp_path / "home"))
    env.pop("NGS_UI_BIOTOOLS_DIR", None)
    script = Path(__file__).resolve().parents[1] / "scripts/hla/install_t1k.py"
    done = subprocess.run([sys.executable, str(script)], env=env, capture_output=True, text=True)
    assert "--install" in done.stdout, done.stderr
    assert list(tmp_path.iterdir()) == []


def test_containers_are_known_to_the_reference_tool():
    from app import default_paths
    assert {hla.OPTITYPE_IMAGE, hla.T1K_IMAGE} <= set(default_paths.CONTAINER_IMAGES)
