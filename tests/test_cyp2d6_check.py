"""CYP2D6 BAM 證據提示（cyp2d6_check, pgx_concordance hook, backfill script), synthetic data."""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from app.services import cyp2d6_check as C, cyp2d6_evidence as E, pgx_concordance as pc, sample_layout  # noqa: E402

RS3892097 = 42128945  # *4


def runner(depth=30, base=30, alt_at=None, calls=None):
    alt_at = alt_at or {}

    def run(cmd):
        if calls is not None:
            calls.append(cmd)
        if "depth" in cmd:
            a, b = map(int, cmd[cmd.index("-r") + 1].split(":")[1].split("-"))
            first = a == E.BASELINE[0]
            return "".join(f"chr22\t{p}\t{base if first else depth}\n" for p in range(a, b + 1, 1000 if first else 1))
        lines = []
        for pos, ref, alt in E.site_keys():
            n = alt_at.get(pos, 0) if len(ref) == len(alt) == 1 else 0
            lines.append(f"chr22\t{pos}\tN\t30\t{'.' * (30 - n) + alt[0] * n}\t{'I' * 30}")
        return "\n".join(lines) + "\n"
    return run


@pytest.fixture
def case(tmp_path, monkeypatch):
    post = tmp_path / "post"
    post.mkdir()
    run = tmp_path / "run"
    (run / "vcf.gz").mkdir(parents=True)
    (run / "bam").mkdir()
    (run / "bam/SRC.bam").write_bytes(b"bam")
    (run / "bam/SRC.bam.bai").touch()
    source = {"pipeline_type": "dragen", "source_sample_id": "SRC",
              "source_vcf_path": str(run / "vcf.gz/SRC.hard-filtered.vcf.gz")}
    data = {"sampleId": "SRC", "genomeBuild": "hg38", "locusAnnotations": [], "cyp2d6": {"genotype": "*1/*4"}}
    monkeypatch.setattr(sample_layout, "state_dir", lambda sid, **kw: post)
    monkeypatch.setattr(sample_layout, "state_file", lambda sid, name, **kw: post / f"{sid}.{name}")
    monkeypatch.setattr(sample_layout, "source_sample_id", lambda sid: "SRC")
    monkeypatch.setattr(sample_layout, "_pipeline_source", lambda sid: source)
    monkeypatch.setattr(pc, "_targeted", lambda sid: (data, "digest"))
    return {"source": source, "data": data, "post": post, "bam": run / "bam/SRC.bam"}


def attach(ours="*1/*1"):
    pgx = {"genes": {"CYP2D6": {"details": {"label": ours, "source_diplotypes": [{"label": ours}]}}}}
    return pc.attach("S-dragen", pgx)


def row(ours="*1/*1"):
    return attach(ours)["concordance"]["genes"]["CYP2D6"]


def test_hint_names_the_side_that_fits_and_changes_nothing_else(case):
    before = attach()
    assert before["concordance"]["genes"]["CYP2D6"]["read_evidence"] == {"state": "missing"}
    assert C.update_sample("S-dragen", samtools=["samtools"], run=runner(alt_at={RS3892097: 15})) == "written"
    after = attach()
    a, b = before["concordance"]["genes"]["CYP2D6"], after["concordance"]["genes"]["CYP2D6"]
    ev = b.pop("read_evidence")
    a.pop("read_evidence")
    assert a == b and before["review_fingerprint"] == after["review_fingerprint"]
    assert ev["state"] == "ready" and "DRAGEN" in ev["label"] and ev["caution"] == ""
    assert ev["reasons"][0].startswith("平台 rs3892097") and "in-house" not in json.dumps(ev, ensure_ascii=False)
    assert all("z " not in line and "（）" not in line for line in ev["reasons"])
    # The same reads favour the platform when the calls are the other way round.
    case["data"]["cyp2d6"]["genotype"] = "*1/*1"
    assert "平台" in row("*1/*4")["read_evidence"]["label"]


def test_no_hint_without_a_mismatch(case):
    assert "read_evidence" not in row("*4/*1")
    case["data"]["genomeBuild"] = "hg19"
    assert "read_evidence" not in row()


def test_same_copies_in_another_arrangement_and_unparsable_calls(case):
    C.update_sample("S-dragen", samtools=["samtools"], run=runner(alt_at={RS3892097: 15}))
    case["data"]["cyp2d6"]["genotype"] = "*1+*4/*5"
    assert row("*1/*4+*5")["read_evidence"]["state"] == "ready"
    case["data"]["cyp2d6"]["genotype"] = "*1/*9999"
    ev = row()["read_evidence"]
    assert ev["label"] == "無法評估" and "*9999" in ev["error"]


def test_unchanged_bam_is_read_once_and_a_changed_one_again(case):
    calls = []
    run = runner(calls=calls)
    assert C.update_sample("S-dragen", samtools=["samtools"], run=run) == "written"
    assert len(calls) == 3
    assert C.update_sample("S-dragen", samtools=["samtools"], run=run) == "current" and len(calls) == 3
    os.utime(case["bam"], ns=(1, 1))
    assert C.update_sample("S-dragen", samtools=["samtools"], run=run) == "written"


def test_evidence_from_another_source_or_damaged_is_not_used(case):
    C.update_sample("S-dragen", samtools=["samtools"], run=runner())
    case["source"]["source_vcf_path"] += ".other"
    assert row()["read_evidence"] == {"state": "stale"}
    case["source"]["source_vcf_path"] = case["source"]["source_vcf_path"][:-6]
    assert row()["read_evidence"]["state"] == "ready"
    (case["post"] / "S-dragen.cyp2d6_evidence.json").write_text("{")
    assert row()["read_evidence"] == {"state": "stale"}


def test_failed_or_empty_reads_are_errors_not_zero_copies(case):
    with pytest.raises(C.EvidenceError, match="深度不足"):
        C.update_sample("S-dragen", samtools=["samtools"], run=runner(base=2))
    with pytest.raises(C.EvidenceError, match="samtools 失敗"):
        C.update_sample("S-dragen", samtools=[sys.executable, "-c", "import sys; sys.exit(3)"])
    case["bam"].with_name("SRC.bam.bai").unlink()
    with pytest.raises(C.EvidenceError, match="找不到 DRAGEN BAM"):
        C.update_sample("S-dragen", samtools=["samtools"], run=runner())
    assert not list(case["post"].iterdir())


def test_a_broken_hint_never_blocks_the_pgx_section(case, monkeypatch):
    monkeypatch.setattr(C, "evidence", lambda *a: 1 / 0)
    pgx = attach()
    assert pgx["concordance"]["message"] == ""
    assert pgx["concordance"]["genes"]["CYP2D6"]["read_evidence"] == {"state": "error"}


def test_platform_noise_table_only_covers_known_positions():
    noise = C.params()["site_noise"]
    keys = {f"{pos}:{alt}" for pos, _ref, alt in E.site_keys()}
    assert noise and set(noise) <= keys and all(0 < v <= 0.15 for v in noise.values())
    assert E.PARAMS["site_noise"] == {}


def test_backfill_counts_and_continues(case, monkeypatch, capsys):
    import backfill_cyp2d6_evidence as B
    monkeypatch.setattr(B.dragen_jobs, "active_sample_ids", lambda: {"BUSY"})
    monkeypatch.setattr(B.sample_layout, "iter_sample_ids", lambda: ["A", "BUSY", "SAME", "BAD"])
    monkeypatch.setattr(B.check, "needs_evidence", lambda sid: sid != "SAME")
    done = []

    def update(sid, force=False):
        if sid == "BAD":
            raise C.EvidenceError("找不到 DRAGEN BAM 或索引")
        done.append(sid)
        return "written"
    monkeypatch.setattr(B.check, "update_sample", update)
    assert B.main(["--all", "--dry-run"]) == 0 and not done
    assert "需要讀取：2" in capsys.readouterr().out
    assert B.main(["--all"]) == 1 and done == ["A"]
    out = capsys.readouterr().out
    assert "已讀取：1" in out and "分析中略過：1" in out and "失敗：1" in out
