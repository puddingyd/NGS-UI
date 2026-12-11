"""scripts/pgx_compare/rerun_pgx_nextflow.py

Unit tests always run. The end-to-end test runs real Nextflow on a stub
pipeline (fixtures/pgx_nextflow) with a fake apptainer; set
NGS_UI_TEST_NEXTFLOW to the nextflow executable to enable it.
"""
import gzip
import json
import os
import stat
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts" / "pgx_compare"))
import rerun_pgx_nextflow as rr  # noqa: E402

FIXTURE = REPO / "tests" / "fixtures" / "pgx_nextflow" / "pgx_annotation.nf"
SID = "26T01086"


def test_parse_variant():
    assert rr.parse_variant("prod:mnp=1") == {"name": "prod", "mnp": 1, "gq": 0, "dp": 0, "flt": 0, "as": "ref"}
    assert rr.parse_variant("x:mnp=0,gq=20,dp=10,as=nocall")["as"] == "nocall"
    for bad in ("bad name:mnp=1", "x:mnp=-1", "x:foo=1", "x:as=drop"):
        with pytest.raises(ValueError):
            rr.parse_variant(bad)


def test_patch_prod_keeps_command_and_publishes_vcf():
    text = FIXTURE.read_text()
    out = rr.patch_module(text, rr.parse_variant("prod:mnp=1"))
    gvcf = out[out.index("process PGX_GVCF {"):out.index("process PGX_OPTITYPE")]
    assert 'publishDir "${params.out_dir}/${sample_id}/pgx_gvcf"' in gvcf
    assert "--max-mnp-distance 1 " in gvcf
    assert "pgx_quality_filter" not in gvcf
    # Nothing outside PGX_GVCF changes.
    assert out.replace(gvcf, "") == text.replace(text[text.index("process PGX_GVCF {"):text.index("process PGX_OPTITYPE")], "")


def test_patch_filter_variant():
    out = rr.patch_module(FIXTURE.read_text(), rr.parse_variant("v:mnp=0,gq=20,dp=10,as=nocall"))
    gvcf = out[out.index("process PGX_GVCF {"):out.index("process PGX_OPTITYPE")]
    assert "--max-mnp-distance 0 " in gvcf and "--max-mnp-distance 1 " not in gvcf
    assert "| base64 -d > pgx_quality_filter.awk" in out
    assert "-v min_gq=20 -v min_dp=10 -v use_filter=0 -v mode=nocall" in out
    lines = out.splitlines()
    awk = next(i for i, l in enumerate(lines) if "-f pgx_quality_filter.awk" in l)
    assert "| bgzip -c > ${sample_id}.pharmcat.vcf.gz" in lines[awk + 1]


def test_patch_refuses_changed_module():
    text = FIXTURE.read_text().replace("--max-mnp-distance 1", "--max-mnp-distance 1 --max-mnp-distance 1")
    with pytest.raises(rr.PatchError):
        rr.patch_module(text, rr.parse_variant("v:mnp=0"))


def test_filter_awk(tmp_path):
    vcf = tmp_path / "in.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        "chr10\t94942255\t.\tG\tA\t5\tLowQual\tDP=14\tGT:AD:DP:GQ\t0/1:13,1:14:3\n"
        "chr19\t15879621\t.\tC\tT\t99\t.\tDP=9\tGT:AD:DP:GQ\t0/1:3,6:9:99\n"
        "chr1\t1\t.\tA\tG\t99\t.\tDP=50\tGT:AD:DP:GQ\t0/0:50,0:50:99\n")
    changes = tmp_path / "c.tsv"
    res = subprocess.run(["awk", "-v", "min_gq=20", "-v", "min_dp=0", "-v", "mode=ref", "-v", f"changes={changes}",
                          "-f", str(rr.FILTER_AWK), str(vcf)], capture_output=True, text=True, check=True)
    body = [l.split("\t")[9] for l in res.stdout.splitlines() if not l.startswith("#")]
    assert body == ["0/0:13,1:14:3", "0/1:3,6:9:99", "0/0:50,0:50:99"]
    assert len(changes.read_text().splitlines()) == 2


def test_filter_awk_uses_filter_column(tmp_path):
    vcf = tmp_path / "in.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        "chr10\t1\t.\tG\tA\t5\tLowQual\tDP=14\tGT:AD:DP:GQ\t0/1:13,1:14:30\n"
        "chr10\t2\t.\tG\tA\t99\tPASS\tDP=9\tGT:AD:DP:GQ\t0/1:3,6:9:5\n"
        "chr10\t3\t.\tG\tA\t5\tLowQual\tDP=50\tGT:AD:DP:GQ\t0/0:50,0:50:99\n")
    changes = tmp_path / "c.tsv"
    res = subprocess.run(["awk", "-v", "min_gq=0", "-v", "min_dp=0", "-v", "use_filter=1", "-v", "mode=ref",
                          "-v", f"changes={changes}", "-f", str(rr.FILTER_AWK), str(vcf)],
                         capture_output=True, text=True, check=True)
    body = [l.split("\t")[9] for l in res.stdout.splitlines() if not l.startswith("#")]
    assert body == ["0/0:13,1:14:30", "0/1:3,6:9:5", "0/0:50,0:50:99"]
    assert len(changes.read_text().splitlines()) == 2
    v = rr.parse_variant("f:mnp=0,flt=1")
    assert "FILTER 非 PASS" in rr.describe(v)
    out = rr.patch_module(FIXTURE.read_text(), v)
    assert "-v use_filter=1" in out


# ------------------------------------------------------------ end to end ---
def _exe(path, text):
    path.write_text(text)
    path.chmod(path.stat().st_mode | stat.S_IEXEC)


FAKE_PHARMCAT = r'''#!/usr/bin/env python3
import gzip, json, sys
calls = {}
for line in gzip.open(sys.argv[1], "rt"):
    if line.startswith("#"):
        continue
    f = line.rstrip("\n").split("\t")
    calls[int(f[1])] = f[9].split(":")[0]
nonref = lambda p: any(a not in "0." for a in calls.get(p, "0/0").replace("|", "/").split("/"))
genes = {"CYP2C9": "*1/*33" if nonref(94942255) else "*1/*1",
         "CYP4F2": "*1/*3" if nonref(15879621) else "*1/*1"}
print(json.dumps({"genes": {"CPIC": {g: {"sourceDiplotypes": [{"label": l}], "variants": []}
                                     for g, l in genes.items()}}}))
'''

FAKE_PARSE = r'''#!/usr/bin/env python3
import json, sys
genes = json.load(open(sys.argv[1]))["genes"]["CPIC"]
print("GENE\tDIPLOTYPE")
for g, v in genes.items():
    print(f"{g}\t{v['sourceDiplotypes'][0]['label']}")
print("MT-RNR1\tReference")
'''

FAKE_GATK = r'''#!/usr/bin/env python3
import gzip, sys
a = sys.argv
out = a[a.index("-O") + 1]
mnp = a[a.index("--max-mnp-distance") + 1]
rows = [("chr10", 94942255, "G", "A", "0/1:13,1:14:3", "5.2"),
        ("chr19", 15879621, "C", "T", "0/1:3,6:9:99", "inf")]
if mnp != "0":
    rows.append(("chr10", 94842865, "CA", "TG", "0/1:6,6:12:50", "80"))
with gzip.open(out, "wt") as fh:
    fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t26T01086\n")
    for c, p, r, x, s, q in sorted(rows):
        fh.write(f"{c}\t{p}\t.\t{r}\t{x}\t{q}\t.\tDP=10\tGT:AD:DP:GQ\t{s}\n")
'''

FAKE_APPTAINER = '''#!/bin/bash
if [ "$1" = "--version" ] || [ "$1" = "version" ]; then echo "apptainer version 1.3.0"; exit 0; fi
while [ $# -gt 0 ]; do case "$1" in *.sif) shift; break;; *) shift;; esac; done
exec "$@"
'''

FAKE_BCFTOOLS = '''#!/bin/bash
[ "$1" = view ] || exit 1
shift
if [ "$1" = -H ]; then zcat "$2" | grep -v '^#'; else zcat "$1"; fi
'''


def _tree(tmp_path):
    bin_ = tmp_path / "bin"
    bin_.mkdir()
    _exe(bin_ / "apptainer", FAKE_APPTAINER)
    _exe(bin_ / "gatk", FAKE_GATK)
    _exe(bin_ / "bcftools", FAKE_BCFTOOLS)
    _exe(bin_ / "bgzip", "#!/bin/bash\nexec gzip -c\n")
    _exe(bin_ / "tabix", '#!/bin/bash\ntouch "${@: -1}.tbi"\n')
    _exe(bin_ / "fake_pharmcat", FAKE_PHARMCAT)
    _exe(bin_ / "fake_parse", FAKE_PARSE)
    env = tmp_path / "env.sh"
    env.write_text(f'export PATH="{bin_}:$PATH"\nexport NXF_OFFLINE=true\n')

    code = tmp_path / "tertiary_code"
    (code / "modules").mkdir(parents=True)
    (code / "modules" / "pgx_annotation.nf").write_text(FIXTURE.read_text())
    sif = tmp_path / "sif"
    sif.mkdir()
    for name in ("stellarpgx_graphtyper2.5.1", "samtools_1.23.1", "gatk_4.6.2.0", "optitype_1.3.5",
                 "pharmcat_3.2.0", "tertiary_python_1.0.0"):
        (sif / f"{name}.sif").write_text("")
    scripts = tmp_path / "scripts"
    scripts.mkdir()
    (scripts / "compare_dragen_pgx.py").write_text("")
    (code / "nextflow_tertiary.config").write_text(f"""
params {{
    run_pgx_cyp2d6 = true
    run_pgx_hla = true
    pharmcat_positions = '{tmp_path}/positions.vcf.gz'
    ref_fasta = '{tmp_path}/ref.fa'
}}
process {{
    withLabel: 'process_low|process_medium|process_high' {{ cpus = 1; memory = 1.GB }}
}}
profiles {{
    dgm {{
        params.sif_dir = '{sif}'
        params.scripts_dir = '{scripts}'
        params.apptainer_base_opts = '--bind /home'
        apptainer.enabled = true
    }}
}}
""")

    run = tmp_path / "run"
    (run / "bam").mkdir(parents=True)
    (run / "bam" / f"{SID}.bam").write_text("bam")
    (run / "bam" / f"{SID}.bam.bai").write_text("bai")
    (run / "vcf.gz").mkdir()
    (run / "vcf.gz" / f"{SID}.hard-filtered.vcf.gz").write_text("vcf")
    (run / "vcf.gz" / f"{SID}.hard-filtered.vcf.gz.tbi").write_text("tbi")
    germ = run / "other" / SID / "germline_seq"
    germ.mkdir(parents=True)
    with gzip.open(germ / f"{SID}.hard-filtered.gvcf.gz", "wt") as fh:
        fh.write('##FILTER=<ID=LowGQ,Description="GQ below threshold">\n#CHROM\n')
    (germ / f"{SID}.targeted.json").write_text(json.dumps({"locusAnnotations": [
        {"gene": "CYP2C9", "genotype": "*1/*1"}, {"gene": "CYP4F2", "genotype": "*3/*1"}]}))

    ui = tmp_path / "tertiary" / f"{SID}-dragen"
    for d in ("07_pgx", "04_mito", "08_postprocessing"):
        (ui / d).mkdir(parents=True)
    (ui / "08_postprocessing" / f"{SID}-dragen.pipeline_source.json").write_text(
        json.dumps({"source_vcf_path": str(run / "vcf.gz" / f"{SID}.hard-filtered.vcf.gz")}))
    (ui / "04_mito" / f"{SID}.mito.tsv").write_text("CHROM\n")
    pub = ui / "07_pgx"
    (pub / f"{SID}.pharmcat.report.json").write_text(json.dumps({"genes": {"CPIC": {
        "CYP2C9": {"sourceDiplotypes": [{"label": "*1/*33"}], "variants": []},
        "CYP4F2": {"sourceDiplotypes": [{"label": "*1/*3"}], "variants": []}}}}))
    (pub / f"{SID}.pgx.tsv").write_text("GENE\tDIPLOTYPE\nCYP2C9\t*1/*33\nCYP4F2\t*1/*3\nMT-RNR1\tReference\n")
    (pub / f"{SID}.outside_calls.tsv").write_text("CYP2D6\t*1/*10\n")
    (pub / f"{SID}.stellarpgx.tsv").write_text("GENE\tDIPLOTYPE\nCYP2D6\t*1/*10\n")
    (pub / f"{SID}.optitype.tsv").write_text("GENE\tALLELE_1\tALLELE_2\tSOURCE\nHLA-A\t*11:01\t*11:01\tOptiType\n")
    return code, env, ui, run


@pytest.mark.skipif(not os.environ.get("NGS_UI_TEST_NEXTFLOW"), reason="set NGS_UI_TEST_NEXTFLOW")
def test_end_to_end(tmp_path, capsys):
    code, env, ui, run = _tree(tmp_path)
    out = tmp_path / "out"
    rc = rr.main(["--sample", SID, "--ui-dir", str(ui), "--run-dir", str(run), "--code-dir", str(code),
                  "--profile", "dgm", "--env-script", str(env), "--nextflow", os.environ["NGS_UI_TEST_NEXTFLOW"],
                  "--out", str(out), "--variant", "prod:mnp=1", "--variant", "m0_gq20:mnp=0,gq=20"])
    text = capsys.readouterr().out
    assert rc == 0, text
    prod = out / "runs" / "prod" / SID
    filt = out / "runs" / "m0_gq20" / SID
    assert (prod / "07_pgx" / f"{SID}.pgx.tsv").read_text() == (ui / "07_pgx" / f"{SID}.pgx.tsv").read_text()
    assert "CYP2C9\t*1/*1" in (filt / "07_pgx" / f"{SID}.pgx.tsv").read_text()
    assert "CYP4F2\t*1/*3" in (filt / "07_pgx" / f"{SID}.pgx.tsv").read_text()
    changes = (filt / "pgx_gvcf" / f"{SID}.pgx_filter_changes.tsv").read_text().splitlines()
    assert len(changes) == 2 and changes[1].startswith("chr10\t94942255")
    assert not (prod / "pgx_gvcf" / f"{SID}.pgx_filter_changes.tsv").exists()
    assert "pgx.tsv            相同" in text
    assert "prod：PGX_GVCF 合併成 MNP 的紀錄 1 個" in text
    assert "m0_gq20：PGX_GVCF 合併成 MNP 的紀錄 0 個" in text
    assert "LowGQ" in text
    assert "prod：PGX_GVCF 輸出重複的紀錄 1 個" in text and "chr19:15879621 C>T QUAL=99" in text
    # StellarPGx / OptiType ran once and were reused by the second variant.
    log = (out / "logs" / "m0_gq20.log").read_text()
    assert "Cached process > PGX_ANNOTATE:PGX_STELLARPGX" in log
    assert "Cached process > PGX_ANNOTATE:PGX_OPTITYPE" in log
