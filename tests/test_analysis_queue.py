"""待分析清單 (services/analysis_queue.py)."""
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "backend"))

from app import config  # noqa: E402
from app.services import analysis_queue as aq  # noqa: E402

SINCE = 1_000_000.0


def touch(path: Path, when: float):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("x")
    os.utime(path, (when, when))


def secondary(root: Path, batch: str, sid: str, *, bam=None, vcf=None, gcnv=None):
    folder = root / batch / sid
    if bam is not None:
        touch(folder / "02_alignment" / f"{sid}.aligned.sorted.bam", bam)
    if vcf is not None:
        touch(folder / "04_snv_indel" / f"{sid}.ensemble.fixed.vcf.gz", vcf)
    if gcnv is not None:
        touch(folder / "05_cnv_sv" / f"{sid}.gcnv.vcf.gz", gcnv)
    return folder


def tertiary(root: Path, ui: str, source: str, vcf: Path, *, acmg=None, cnv=None):
    folder = root / ui
    post = folder / "08_postprocessing"
    post.mkdir(parents=True)
    (post / f"{ui}.pipeline_source.json").write_text(json.dumps({
        "source_sample_id": source, "source_vcf_path": str(vcf), "pipeline_type": "nckuh",
        "annotated_at": "2026-12-01T00:00:00"}))
    if acmg is not None:
        touch(folder / "03_acmg" / f"{source}.snv_indel.acmg.tsv", acmg)
    if cnv is not None:
        touch(folder / "06_cnv_sv" / f"{source}.cnv.annotated.tsv", cnv)
    return folder


@pytest.fixture
def env(tmp_path, monkeypatch):
    sec = tmp_path / "nextflow_output"
    ter = tmp_path / "tertiary_output"
    sec.mkdir(); ter.mkdir()
    monkeypatch.setattr(config, "PIPELINE_OUT_ROOT", ter)
    monkeypatch.setattr(config, "DATA_ROOT", tmp_path / "data")
    state = {"fastq": {}, "folders": {}}

    def inputs():
        vcf_rows = {}
        for name, paths in state["folders"].items():
            for p in paths:
                vcf = Path(p) / "04_snv_indel" / f"{name}.ensemble.fixed.vcf.gz"
                if vcf.is_file():
                    vcf_rows[str(vcf)] = {"path": str(vcf), "sample_id": name, "sample_dir": p,
                                          "input_dir": p, "batch_dir": str(Path(p).parent),
                                          "run": Path(p).parent.name, "mito_vcf": "", "size": 1, "mtime": 1}
        return state["fastq"], vcf_rows, state["folders"], {"updated_at": "x"}

    monkeypatch.setattr(aq, "_index_inputs", inputs)
    monkeypatch.setattr(aq, "secondary_roots", lambda: [str(sec)])
    return sec, ter, state


def add(state, folder: Path):
    state["folders"].setdefault(folder.name, set()).add(str(folder))


def test_scan_reasons(env):
    sec, ter, state = env
    new = SINCE + 100
    state["fastq"] = {s: [{"sample_id": s, "fastq_1": f"/f/{s}_R1", "fastq_2": f"/f/{s}_R2", "run": "r"}]
                      for s in ("26WE0200", "25WE0001", "26WE0300", "26WE0301", "26WE0302", "26WE0303",
                                "26WE0304", "26WE0305", "26T00001", "26WE0400T")}
    add(state, secondary(sec, "old", "25WE0001", bam=SINCE - 5, vcf=SINCE - 5, gcnv=SINCE - 5))
    add(state, secondary(sec, "b", "26WE0300", bam=new, vcf=new))                     # no gCNV
    add(state, secondary(sec, "b", "26WE0301", bam=new + 50, vcf=new + 50, gcnv=new))  # gCNV older
    ok = {}
    for sid in ("26WE0302", "26WE0303", "26WE0304", "26WE0305"):
        ok[sid] = secondary(sec, "b", sid, bam=new, vcf=new + 1, gcnv=new + 2)
        add(state, ok[sid])
    vcf = lambda f: f / "04_snv_indel" / f"{f.name}.ensemble.fixed.vcf.gz"
    # 0302: no tertiary; 0303: up to date; 0304: older tertiary; 0305: tertiary from another folder
    tertiary(ter, "26WE0303-nckuh", "26WE0303", vcf(ok["26WE0303"]), acmg=new + 10, cnv=new + 10)
    tertiary(ter, "26WE0304-nckuh", "26WE0304", vcf(ok["26WE0304"]), acmg=new + 10, cnv=new)
    other = secondary(sec, "a", "26WE0305", bam=new - 50, vcf=new - 50, gcnv=new - 50)
    add(state, other)
    tertiary(ter, "26WE0305-nckuh", "26WE0305", vcf(other), acmg=new + 10, cnv=new + 10)

    data = aq.scan(since=SINCE)
    sec_reasons = {r["sample_id"]: r["reason"] for r in data["secondary"]}
    assert sec_reasons == {
        "26WE0200": "有 FASTQ，還沒有二級結果",
        "25WE0001": "二級早於 alt-aware 修正",
        "26WE0300": "二級未完成",
        "26WE0301": "二級未完成",
    }
    ter_reasons = {r["sample_id"]: r["reason"] for r in data["tertiary"]}
    assert ter_reasons == {
        "26WE0302": "已跑二級，還沒跑三級",
        "26WE0304": "三級早於二級",
        "26WE0305": "三級用的是較舊的二級",
    }
    row = next(r for r in data["tertiary"] if r["sample_id"] == "26WE0302")
    assert row["ui_sample_id"] == "26WE0302-nckuh"
    assert row["vcf"]["path"] == str(vcf(ok["26WE0302"]))
    assert data["secondary"][0]["fastq"]["fastq_1"].startswith("/f/")
    dup = {d["sample_id"]: d for d in data["duplicates"]}
    assert set(dup) == {"26WE0305"}
    folders = {f["batch"]: f for f in dup["26WE0305"]["folders"]}
    assert folders["a"]["used_by"] == ["26WE0305-nckuh"] and not folders["a"]["latest"]
    assert folders["b"]["latest"] and folders["b"]["used_by"] == []


def test_delete_plan_and_script(env, tmp_path):
    sec, ter, state = env
    new = time.time() - 7200
    used = secondary(sec, "a", "26WE0500", bam=new, vcf=new, gcnv=new)
    spare = secondary(sec, "b", "26WE0500", bam=new - 10, vcf=new - 10, gcnv=new - 10)
    newest = secondary(sec, "c", "26WE0500", bam=new + 10, vcf=new + 10, gcnv=new + 10)
    for f in (used, spare, newest):
        add(state, f)
        for d in [f] + [p for p in f.rglob("*") if p.is_dir()]:
            os.utime(d, (new, new))
    tertiary(ter, "26WE0500-nckuh", "26WE0500", used / "04_snv_indel" / "26WE0500.ensemble.fixed.vcf.gz",
             acmg=new, cnv=new)
    data = aq.scan(since=0)
    with pytest.raises(aq.DeleteRefused, match="三級"):
        aq.plan_delete([str(used)], data)
    with pytest.raises(aq.DeleteRefused, match="不在"):
        aq.plan_delete([str(tmp_path)], data)
    out = aq.delete_command([str(spare)], data)
    assert out["targets"][0]["path"] == str(spare)
    command = out["command"]
    assert command.startswith("sudo python3 - <<'NGSUI_DELETE_SECONDARY'")
    script = command.split("\n", 1)[1].rsplit("NGSUI_DELETE_SECONDARY", 1)[0]
    answer = tmp_path / "answer"
    answer.write_text("DELETE\n")
    runnable = script.replace("os.geteuid() != 0", "False").replace('"/dev/tty"', repr(str(answer)))
    result = subprocess.run([sys.executable, "-c", runnable], capture_output=True, text=True)
    assert result.returncode == 0, result.stdout + result.stderr
    assert not spare.exists() and used.exists() and newest.exists()
    # The cached list is stale: the tertiary now uses `newest`. The script
    # re-reads the markers on the host and refuses.
    state["folders"]["26WE0500"].discard(str(spare))
    stale = aq.scan(since=0)
    marker = ter / "26WE0500-nckuh" / "08_postprocessing" / "26WE0500-nckuh.pipeline_source.json"
    record = json.loads(marker.read_text())
    record["source_vcf_path"] = str(newest / "04_snv_indel" / "26WE0500.ensemble.fixed.vcf.gz")
    marker.write_text(json.dumps(record))
    stale_cmd = aq.delete_command([str(newest)], stale)["command"]
    script = stale_cmd.split("\n", 1)[1].rsplit("NGSUI_DELETE_SECONDARY", 1)[0]
    runnable = script.replace("os.geteuid() != 0", "False").replace('"/dev/tty"', repr(str(answer)))
    result = subprocess.run([sys.executable, "-c", runnable], capture_output=True, text=True)
    assert result.returncode == 1 and "三級" in result.stdout
    assert newest.exists()


def test_cannot_delete_every_folder(env):
    sec, ter, state = env
    a = secondary(sec, "a", "26WE0600", bam=1, vcf=1, gcnv=1)
    b = secondary(sec, "b", "26WE0600", bam=2, vcf=2, gcnv=2)
    add(state, a); add(state, b)
    data = aq.scan(since=0)
    with pytest.raises(aq.DeleteRefused, match="全部"):
        aq.plan_delete([str(a), str(b)], data)


def test_cache_roundtrip(env):
    data = aq.refresh()
    assert aq.load()["updated_at"] == data["updated_at"]
    assert not aq.stale(data)
    view = aq.view(data)
    assert view["refreshing"] is False


def test_view_maps_old_reasons():
    data = {"secondary": [{"sample_id": "26WE1", "reason": "二級沒有 gCNV"},
                          {"sample_id": "26WE2", "reason": "gCNV 早於 BAM"},
                          {"sample_id": "26WE3", "reason": "二級早於 alt-aware 修正"}], "tertiary": []}
    reasons = [r["reason"] for r in aq.view(data)["secondary"]]
    assert reasons == ["二級未完成", "二級未完成", "二級早於 alt-aware 修正"]


def test_secondary_finish_refreshes_queue_once_per_attempt(tmp_path, monkeypatch):
    from app.services import analysis_queue, secondary_analysis

    calls = []
    monkeypatch.setattr(analysis_queue, "spawn_refresh", lambda refresh_index=False: calls.append(refresh_index))
    job = tmp_path / "B1"
    job.mkdir()
    (job / "tmux.log").write_text("[NGS2] DONE\n")
    secondary_analysis._queue_refresh_once(job, {"attempt": 1})
    secondary_analysis._queue_refresh_once(job, {"attempt": 1})
    assert calls == [True]
    secondary_analysis._queue_refresh_once(job, {"attempt": 2})
    assert calls == [True, True]
    # Old batches (finished long ago) do not trigger a rescan.
    old = tmp_path / "B0"
    old.mkdir()
    (old / "tmux.log").write_text("[NGS2] DONE\n")
    os.utime(old / "tmux.log", (1, 1))
    secondary_analysis._queue_refresh_once(old, {"attempt": 1})
    assert calls == [True, True]
