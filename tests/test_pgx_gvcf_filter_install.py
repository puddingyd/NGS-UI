"""docs/ops/pgx_gvcf_filter/apply_pgx_gvcf_filter.py (production PGX_GVCF fix).

Runs on the fixture copy of the production process. The end-to-end test needs
NGS_UI_TEST_NEXTFLOW (nextflow executable).
"""
import importlib.util
import os
import re
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tests"))
import test_pgx_rerun_nextflow as study  # noqa: E402  (also adds scripts/pgx_compare)

rr = study.rr
SID = study.SID
SPEC = importlib.util.spec_from_file_location(
    "apply_pgx_gvcf_filter", REPO / "docs" / "ops" / "pgx_gvcf_filter" / "apply_pgx_gvcf_filter.py")
fix = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(fix)
TEXT = study.FIXTURE.read_text()


def _code(tmp_path, text=TEXT):
    code = tmp_path / "code"
    (code / "modules").mkdir(parents=True)
    module = code / "modules" / "pgx_annotation.nf"
    module.write_text(text)
    return module, ["--tertiary-code", str(code), "--stage-dir", str(tmp_path / "stage")]


def _block(text):
    return text[text.index("process PGX_GVCF {"):text.index("process PGX_OPTITYPE")]


def test_only_pgx_gvcf_changes():
    out = fix.edit_module(TEXT)
    old, new = _block(TEXT), _block(out)
    assert out.replace(new, old).replace(fix.NEW_NOTE, fix.OLD_NOTE) == TEXT
    added = [l for l in new.splitlines() if l not in old.splitlines()]
    removed = [l for l in old.splitlines() if l not in new.splitlines()]
    assert removed == ["        --max-mnp-distance 1 \\"]
    assert len(added) == 4 and "        --max-mnp-distance 0 \\" in added
    lines = new.splitlines()
    i = next(i for i, l in enumerate(lines) if "FILTER to 0/0" in l)
    assert lines[i - 1].endswith("\\") and lines[i].endswith("\\")
    assert "| bgzip -c > ${sample_id}.pharmcat.vcf.gz" in lines[i + 1]


@pytest.mark.parametrize("bad", [
    TEXT.replace("--max-mnp-distance 1 \\", "--max-mnp-distance 2 \\"),
    TEXT.replace("--max-mnp-distance 1 \\", "\\"),
    TEXT.replace("| bgzip -c > ${sample_id}.pharmcat.vcf.gz", "| bgzip > ${sample_id}.pharmcat.vcf.gz"),
    TEXT.replace("    bcftools view ${sample_id}.raw.vcf.gz", "    zcat ${sample_id}.raw.vcf.gz"),
    TEXT.replace("process PGX_GVCF {", "process PGX_OTHER {"),
    TEXT + "\nprocess PGX_GVCF {\n}\n",
    TEXT.replace("\n", "\r\n"),
])
def test_refuses_unexpected_module(tmp_path, bad):
    with pytest.raises(fix.PatchError):
        fix.edit_module(bad)


def test_preview_install_restore(tmp_path, capsys):
    module, args = _code(tmp_path)
    assert fix.main(args + ["--install"]) == 1  # no preview yet
    assert fix.main(args) == 0
    assert module.read_text() == TEXT
    assert "+        --max-mnp-distance 0" in capsys.readouterr().out
    module.write_text(TEXT + "\n")  # changed after the preview
    assert fix.main(args + ["--install"]) == 1
    assert module.read_text() == TEXT + "\n"
    module.write_text(TEXT)
    assert fix.main(args + ["--install"]) == 0
    assert module.read_text() == fix.edit_module(TEXT)
    backup, = module.parent.glob("*.bak-*")
    assert backup.read_text() == TEXT
    undo = capsys.readouterr().out.strip().splitlines()[-1].strip()
    assert fix.main(args) == 1  # already installed
    assert fix.main(args + ["--install"]) == 1
    subprocess.run(undo, shell=True, check=True)
    assert module.read_text() == TEXT


def _awk_program():
    line = next(l for l in fix.edit_module(TEXT).splitlines() if "FILTER to 0/0" in l)
    program = re.search(r"awk '(.*)' \\$", line).group(1)
    return program.replace("\\$", "$").replace("\\t", "\t")  # what Groovy does to the string


def test_same_genotypes_as_the_validated_filter(tmp_path):
    head = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
    rows, pos = [], 0
    for gt in ("0/0", "0|0", "./.", ".", "0/1", "1/0", "0|1", "1|1", "1/1", "1/2", "./1", "0/10", "1", "0"):
        for flt in ("LowQual", ".", "PASS", "LowQual;Other"):
            for fmt, tail in (("GT:AD:DP:GQ:PL", ":13,1:14:3:3,0,200"), ("GT", ""),
                              ("GT:AD:DP:GQ:PGT:PID:PS", ":1,2:3:9:0|1:94_A_G:94")):
                pos += 1
                rows.append(f"chr10\t{pos}\t.\tG\tA\t5\t{flt}\tDP=14\t{fmt}\t{gt}{tail}\n")
    vcf = tmp_path / "in.vcf"
    vcf.write_text(head + "".join(rows))
    ours = subprocess.run(["awk", _awk_program(), str(vcf)], capture_output=True, text=True, check=True)
    ref = subprocess.run(["awk", "-v", "min_gq=0", "-v", "min_dp=0", "-v", "use_filter=1", "-v", "mode=ref",
                          "-v", f"changes={tmp_path / 'c.tsv'}", "-f", str(rr.FILTER_AWK), str(vcf)],
                         capture_output=True, text=True, check=True)
    assert ours.stdout == ref.stdout
    changed = (tmp_path / "c.tsv").read_text().splitlines()[1:]
    assert len(changed) == 9 * 2 * 3  # 9 non-reference genotypes, 2 failing FILTERs, 3 FORMATs
    assert len(ours.stderr.splitlines()) == len(changed)


@pytest.mark.skipif(not os.environ.get("NGS_UI_TEST_NEXTFLOW"), reason="set NGS_UI_TEST_NEXTFLOW")
def test_installed_module_runs_in_nextflow(tmp_path, capsys):
    code, env, ui, run = study._tree(tmp_path)
    gatk = tmp_path / "bin" / "gatk"
    # The false CYP2C9 call of 26T01086 carries LowQual in the real GATK output.
    gatk.write_text(study.FAKE_GATK.replace(r"\t{q}\t.\tDP", r"\t{q}\t{'LowQual' if p == 94942255 else '.'}\tDP"))
    args = ["--tertiary-code", str(code), "--stage-dir", str(tmp_path / "stage")]
    assert fix.main(args) == 0 and fix.main(args + ["--install"]) == 0
    out = tmp_path / "out"
    # mnp=0 leaves the installed process as it is (the study tool only adds a publishDir).
    rc = rr.main(["--sample", SID, "--ui-dir", str(ui), "--run-dir", str(run), "--code-dir", str(code),
                  "--profile", "dgm", "--env-script", str(env), "--nextflow", os.environ["NGS_UI_TEST_NEXTFLOW"],
                  "--out", str(out), "--variant", "installed:mnp=0"])
    text = capsys.readouterr().out
    assert rc == 0, text
    pgx = (out / "runs" / "installed" / SID / "07_pgx" / f"{SID}.pgx.tsv").read_text()
    assert "CYP2C9\t*1/*1" in pgx and "CYP4F2\t*1/*3" in pgx
    assert "合併成 MNP 的紀錄 0 個" in text
    errs = "".join(p.read_text() for p in (out / "work").glob("*/*/.command.err"))
    assert errs.count("FILTER to 0/0:\tchr10\t94942255\tG\tA\tLowQual\t0/1:13,1:14:3") == 1
