"""Research-only flank rescue of target-edge P/LP sites (in-house WES)."""
from __future__ import annotations

import csv
import gzip
import importlib.util
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "backend"))

from app.services import flank_rescue, snv_review  # noqa: E402

CLINVAR = """##fileformat=VCFv4.1
##fileDate=2026-12-01
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
11\t2171856\t11\tC\tT\t.\t.\tCLNSIG=Pathogenic;GENEINFO=TH:7054;MC=SO:0001623|5_prime_UTR_variant
11\t2171700\t12\tC\tT\t.\t.\tCLNSIG=Likely_pathogenic;GENEINFO=TH:7054
11\t2171870\t13\tG\tA\t.\t.\tCLNSIG=Benign;GENEINFO=TH:7054
11\t2171875\t14\tG\tA\t.\t.\tCLNSIG=Conflicting_classifications_of_pathogenicity;GENEINFO=TH:7054
11\t2172000\t15\tG\tA\t.\t.\tCLNSIG=Pathogenic;GENEINFO=TH:7054
11\t2199950\t16\tG\tGA\t.\t.\tCLNSIG=Pathogenic/Likely_pathogenic;GENEINFO=X:1;MC=SO:1|splice_acceptor_variant
MT\t3243\t17\tA\tG\t.\t.\tCLNSIG=Pathogenic
11\t2199960\t18\tN\t<DEL>\t.\t.\tCLNSIG=Pathogenic
"""
BED = "chr11\t2171633\t2171837\tCEX\nchr11\t2200000\t2200100\tCEX2\n"


def _inputs(tmp_path):
    clinvar = tmp_path / "clinvar.vcf.gz"
    with gzip.open(clinvar, "wt") as handle:
        handle.write(CLINVAR)
    bed = tmp_path / "targets.bed"
    bed.write_text(BED)
    return clinvar, bed


def test_site_list_keeps_plp_just_outside_target(tmp_path):
    clinvar, bed = _inputs(tmp_path)
    out = tmp_path / "sites"
    manifest = flank_rescue.build_sites(clinvar=clinvar, bed=bed, out_dir=out)
    assert manifest["clinvar_release"] == "2026-12-01"
    # 2171700 in target; 2172000 is 163 bp out; benign / conflicting / MT / <DEL> dropped
    assert manifest["counts"] == {"plp": 4, "in_target": 1, "outside_pad": 1, "kept": 2}
    sites = flank_rescue.load_sites(out)
    assert set(sites) == {("chr11", 2171856, "C", "T"), ("chr11", 2199950, "G", "GA")}
    assert sites[("chr11", 2171856, "C", "T")]["DISTANCE"] == "19"   # TH c.-70G>A
    assert sites[("chr11", 2171856, "C", "T")]["GENE"] == "TH"
    windows = (out / "windows.bed").read_text().splitlines()
    assert windows == ["chr11\t2171755\t2171956", "chr11\t2199849\t2200050"]


def test_ensure_sites_rebuilds_only_when_clinvar_changes(tmp_path):
    clinvar, bed = _inputs(tmp_path)
    out = tmp_path / "sites"
    flank_rescue.ensure_sites(out, clinvar=clinvar, bed=bed, log=lambda _m: None)
    built = (out / "manifest.json").read_text()
    flank_rescue.ensure_sites(out, clinvar=clinvar, bed=bed, log=lambda _m: None)
    assert (out / "manifest.json").read_text() == built
    with gzip.open(clinvar, "wt") as handle:
        handle.write(CLINVAR.replace("2026-12-01", "2026-12-08"))
    assert not flank_rescue.sites_current(out, clinvar=clinvar, bed=bed)
    assert flank_rescue.ensure_sites(out, clinvar=clinvar, bed=bed, log=lambda _m: None)["clinvar_release"] == "2026-12-08"


def _vcf(path, records):
    with gzip.open(path, "wt") as handle:
        handle.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP_DV\tP_HC\n")
        for record in records:
            handle.write("\t".join(record) + "\n")


def test_filter_keeps_called_clinvar_alleles_only(tmp_path):
    sites = {("chr11", 2171856, "C", "T"): {"GENE": "TH", "CLNSIG": "Pathogenic", "VARIATION_ID": "11", "DISTANCE": "19"},
             ("chr11", 2199950, "G", "GA"): {"GENE": "X", "CLNSIG": "Pathogenic", "VARIATION_ID": "16", "DISTANCE": "50"}}
    src = tmp_path / "in.vcf.gz"
    _vcf(src, [
        ["chr11", "2171856", ".", "C", "T", "50", "PASS", ".", "GT:DP:AD", "0/1:25:15,10", "0/1:24:14,10"],
        ["chr11", "2171856", ".", "C", "G", "50", "PASS", ".", "GT:DP:AD", "0/1:25:15,10", "./.:.:."],   # other allele
        ["chr11", "2171860", ".", "A", "T", "50", "PASS", ".", "GT:DP:AD", "0/1:25:15,10", "0/1:24:14,10"],  # not ClinVar
        ["chr11", "2199950", ".", "G", "GA", "50", "PASS", ".", "GT:DP:AD", "./.:.:.", "0/0:30:30,0"],   # not carried
    ])
    dst = tmp_path / "out.vcf"
    kept = flank_rescue.filter_to_sites(src, dst, sites)
    assert [k["id"] for k in kept] == ["chr11-2171856-C-T"]
    assert kept[0]["callers"]["DV"] == {"GT": "0/1", "DP": "25", "AD": "15,10"}
    body = [line for line in dst.read_text().splitlines() if not line.startswith("#")]
    assert len(body) == 1 and dst.read_text().count("#CHROM") == 1


def test_secondary_sex_follows_the_secondary_samplesheet(tmp_path):
    batch = tmp_path / "WES_23WE_re"
    (batch / "23WE0094R").mkdir(parents=True)
    (batch / "samplesheet.csv").write_text("sample,fastq_1,fastq_2,sex\n23WE0094R,a,b,unknown\n23WE0001,a,b,male\n")
    assert flank_rescue.secondary_sex(batch / "23WE0094R", "23WE0094R") == "F"
    assert flank_rescue.secondary_sex(batch / "23WE0001", "23WE0001") == "M"
    assert flank_rescue.secondary_sex(tmp_path / "nowhere" / "x", "x") == "F"


def test_call_sample_runs_secondary_callers_and_keeps_matches(tmp_path, monkeypatch):
    ref_dir = tmp_path / "ref"
    ref_dir.mkdir()
    fasta = ref_dir / "Homo_sapiens_assembly38.fasta"
    for path in (fasta, ref_dir / "Homo_sapiens_assembly38.fasta.fai", ref_dir / "Homo_sapiens_assembly38.dict",
                 ref_dir / "sex_ploidy_GRCh38.txt", tmp_path / "haploid_het.awk",
                 tmp_path / "gatk.sif", tmp_path / "dv.sif", tmp_path / "bcftools.sif"):
        path.write_text("x")
    monkeypatch.setenv("NGS_UI_FLANK_RESCUE_FASTA", str(fasta))
    monkeypatch.setenv("NGS_UI_FLANK_RESCUE_PLOIDY", str(ref_dir / "sex_ploidy_GRCh38.txt"))
    monkeypatch.setenv("NGS_UI_FLANK_RESCUE_HAPLOID_AWK", str(tmp_path / "haploid_het.awk"))
    monkeypatch.setenv("NGS_UI_GATK_SIF", str(tmp_path / "gatk.sif"))
    monkeypatch.setenv("NGS_UI_DEEPVARIANT_SIF", str(tmp_path / "dv.sif"))
    monkeypatch.setenv("NGS_UI_BCFTOOLS_SIF", str(tmp_path / "bcftools.sif"))
    monkeypatch.setenv("NGS_UI_FLANK_RESCUE_SCREEN", "0")
    clinvar, bed = _inputs(tmp_path)
    sites_dir = tmp_path / "sites"
    flank_rescue.build_sites(clinvar=clinvar, bed=bed, out_dir=sites_dir)
    input_dir = tmp_path / "WES_23WE_re" / "23WE0094R"
    (input_dir / "02_alignment").mkdir(parents=True)
    for name in ("23WE0094R.aligned.sorted.bam", "23WE0094R.aligned.sorted.bam.bai", "23WE0094R.recal.txt"):
        (input_dir / "02_alignment" / name).write_text("x")
    secondary = {p: p.read_bytes() for p in (input_dir / "02_alignment").iterdir()}
    commands = []

    def runner(command):
        commands.append(command)
        text = " ".join(command)
        if "ensemble.sh" in text:
            work = Path(command[-1].split("cd ", 1)[1].split(" &&")[0])
            script = (work / "ensemble.sh").read_text()
            assert "23WE0094R-flank-rescue_DV" in script and "23WE0094R-flank-rescue_HC F" in script
            _vcf(work / "ensemble.norm.vcf.gz", [
                ["chr11", "2171856", ".", "C", "T", "50", "PASS", ".", "GT:DP:AD", "0/1:25:15,10", "0/1:24:14,10"]])
        elif text.startswith("apptainer exec") and "bcftools view" in text:
            out = Path(command[-1].split(" -o ", 1)[1].split(" ")[0])
            out.write_text("vcf")

    out_dir = tmp_path / "job" / "23WE0094R-flank-rescue"
    summary = flank_rescue.call_sample(source_sample_id="23WE0094R", input_dir=input_dir, out_dir=out_dir,
                                         sites_directory=sites_dir, runner=runner, log=lambda _m: None)
    assert summary["called"] == 1 and summary["sex"] == "F"
    assert summary["variants"][0]["id"] == "chr11-2171856-C-T"
    assert (out_dir / "04_snv_indel" / "23WE0094R-flank-rescue.ensemble.fixed.vcf.gz").is_file()
    joined = [" ".join(c) for c in commands]
    assert any("ApplyBQSR" in c and "--bqsr-recal-file" in c for c in joined)
    hc = next(c for c in joined if "HaplotypeCaller" in c)
    assert "--alleles" not in hc and "bqsr.bam" in hc and "StandardHCAnnotation" in hc
    dv = next(c for c in joined if "run_deepvariant" in c)
    assert "--model_type=WES" in dv and "23WE0094R.aligned.sorted.bam" in dv
    assert not (out_dir / ".work").exists()
    assert {p: p.read_bytes() for p in (input_dir / "02_alignment").iterdir()} == secondary


def _sam(pos, cigar, seq, chrom="chr11"):
    return f"r\t0\t{chrom}\t{pos}\t60\t{cigar}\t*\t0\t0\t{seq}\t*\n"


SNV = ("chr11", 2171856, "C", "T")
INS = ("chr11", 2199950, "G", "GA")


def test_count_alt_reads_counts_alt_bases_and_indel_evidence():
    lines = [
        _sam(2171851, "10M", "AAAAATAAAA"),            # T at 2171856
        _sam(2171851, "10M", "AAAAACAAAA"),            # reference base
        _sam(2171853, "2S8M", "GGAAATAAAA"),           # clip too short; T at 2171856
        _sam(2171840, "10M", "AAAAAAAAAA"),            # ends before the site
        _sam(2199930, "15M2I15M", "A" * 32),           # insertion 5 bp after the site
        _sam(2199900, "20M12S", "A" * 32),             # long clip, 30 bp away (outside slop 25)
        _sam(2199940, "6M12S", "A" * 18),              # long clip 4 bp before the site
        _sam(2199990, "20M", "A" * 20),                # no evidence
        _sam(2171856, "5M", "TAAAA", chrom="chr1"),    # other chromosome
    ]
    counts = flank_rescue.count_alt_reads(lines, [SNV, INS])
    assert counts == {SNV: 2, INS: 2}


def test_screen_skips_callers_without_evidence_and_narrows_windows(tmp_path, monkeypatch):
    ref_dir = tmp_path / "ref"
    ref_dir.mkdir()
    fasta = ref_dir / "Homo_sapiens_assembly38.fasta"
    for path in (fasta, ref_dir / "Homo_sapiens_assembly38.fasta.fai", ref_dir / "Homo_sapiens_assembly38.dict",
                 ref_dir / "sex_ploidy_GRCh38.txt", tmp_path / "haploid_het.awk",
                 tmp_path / "gatk.sif", tmp_path / "dv.sif", tmp_path / "bcftools.sif"):
        path.write_text("x")
    for name, value in (("NGS_UI_FLANK_RESCUE_FASTA", fasta),
                        ("NGS_UI_FLANK_RESCUE_PLOIDY", ref_dir / "sex_ploidy_GRCh38.txt"),
                        ("NGS_UI_FLANK_RESCUE_HAPLOID_AWK", tmp_path / "haploid_het.awk"),
                        ("NGS_UI_GATK_SIF", tmp_path / "gatk.sif"), ("NGS_UI_DEEPVARIANT_SIF", tmp_path / "dv.sif"),
                        ("NGS_UI_BCFTOOLS_SIF", tmp_path / "bcftools.sif")):
        monkeypatch.setenv(name, str(value))
    monkeypatch.delenv("NGS_UI_FLANK_RESCUE_SCREEN", raising=False)
    monkeypatch.delenv("NGS_UI_FLANK_RESCUE_MIN_ALT_READS", raising=False)
    monkeypatch.setattr(flank_rescue, "samtools_command", lambda binds: ["samtools"])
    clinvar, bed = _inputs(tmp_path)
    sites_dir = tmp_path / "sites"
    flank_rescue.build_sites(clinvar=clinvar, bed=bed, out_dir=sites_dir)
    assert len((sites_dir / "windows.bed").read_text().splitlines()) == 2
    input_dir = tmp_path / "b" / "S"
    (input_dir / "02_alignment").mkdir(parents=True)
    for name in ("S.aligned.sorted.bam", "S.aligned.sorted.bam.bai", "S.recal.txt"):
        (input_dir / "02_alignment" / name).write_text("x")

    def run(reads, runner):
        views = []

        def read_lines(command):
            views.append(command)
            assert command[:2] == ["samtools", "view"] and "-M" in command and "1796" in command
            return iter(reads)
        return views, flank_rescue.call_sample(
            source_sample_id="S", input_dir=input_dir, out_dir=tmp_path / "o", sites_directory=sites_dir,
            runner=runner, read_lines=read_lines, log=lambda _m: None)

    # Three reads with the ALT base: below the threshold of four, callers not run.
    commands = []
    views, summary = run([_sam(2171851, "10M", "AAAAATAAAA")] * 3, commands.append)
    assert len(views) == 1 and commands == []
    assert summary["called"] == 0 and summary["sites_called_on"] == 0
    assert summary["screen"]["status"] == "done" and summary["screen"]["flagged"] == []
    assert "callers not run" in flank_rescue.describe(summary)

    # Four reads: only the window with that site goes to the callers.
    seen = []

    def runner(command):
        text = " ".join(command)
        if "HaplotypeCaller" in text or "run_deepvariant" in text:
            seen.append((tmp_path / "o" / ".work" / "windows.bed").read_text())
        if "ensemble.sh" in text:
            work = Path(command[-1].split("cd ", 1)[1].split(" &&")[0])
            _vcf(work / "ensemble.norm.vcf.gz", [
                ["chr11", "2171856", ".", "C", "T", "50", "PASS", ".", "GT:DP:AD", "0/1:25:15,10", "0/1:24:14,10"]])
        elif text.startswith("apptainer exec") and "bcftools view" in text:
            Path(command[-1].split(" -o ", 1)[1].split(" ")[0]).write_text("vcf")

    _views, summary = run([_sam(2171851, "10M", "AAAAATAAAA")] * 4, runner)
    assert summary["called"] == 1 and summary["sites_called_on"] == 1 and summary["windows_called"] == 1
    assert summary["screen"]["flagged"] == [{"id": "chr11-2171856-C-T", "alt_reads": 4}]
    assert len(seen) == 2 and all(text.count("\n") == 1 and "chr11\t21717" in text for text in seen)
    assert "called 1/1 sites" in flank_rescue.describe(summary)

    # A failing screen calls every site, as before.
    def broken(command):
        raise RuntimeError("samtools: index missing")

    seen.clear()
    summary = flank_rescue.call_sample(
        source_sample_id="S", input_dir=input_dir, out_dir=tmp_path / "o", sites_directory=sites_dir,
        runner=runner, read_lines=broken, log=lambda _m: None)
    assert summary["screen"]["status"] == "failed" and summary["sites_called_on"] == 2
    assert len(seen) == 2 and all(text.count("\n") == 2 for text in seen)


def test_min_alt_reads_setting(monkeypatch):
    monkeypatch.delenv("NGS_UI_FLANK_RESCUE_MIN_ALT_READS", raising=False)
    assert flank_rescue.min_alt_reads() == 4
    monkeypatch.setenv("NGS_UI_FLANK_RESCUE_MIN_ALT_READS", "6")
    assert flank_rescue.min_alt_reads() == 6
    monkeypatch.setenv("NGS_UI_FLANK_RESCUE_SCREEN", "0")
    assert not flank_rescue.screen_enabled()


def test_call_sample_reports_missing_resources(tmp_path, monkeypatch):
    monkeypatch.setenv("NGS_UI_FLANK_RESCUE_FASTA", str(tmp_path / "none.fasta"))
    clinvar, bed = _inputs(tmp_path)
    flank_rescue.build_sites(clinvar=clinvar, bed=bed, out_dir=tmp_path / "sites")
    with pytest.raises(FileNotFoundError, match="BAM"):
        flank_rescue.call_sample(source_sample_id="S", input_dir=tmp_path / "S", out_dir=tmp_path / "o",
                                   sites_directory=tmp_path / "sites", runner=lambda c: None, log=lambda _m: None)


RAW = (
    "CHROM\tPOS\tREF\tALT\tGENE\tTRANSCRIPT\tHGVS_C\tHGVS_P\tCONSEQUENCE\tIMPACT\tDP_DV\tCLINVAR_SIG\tGNOMAD_G_AF\n"
    "chr11\t2168614\tG\tA\tTH\tNM_1\tc.364C>T\tp.R122*\tstop_gained\tHIGH\t40\tPathogenic\t\n"
)
RESCUE = (
    "CHROM\tPOS\tREF\tALT\tGENE\tTRANSCRIPT\tHGVS_C\tHGVS_P\tCONSEQUENCE\tIMPACT\tDP_DV\tCLINVAR_SIG\tGNOMAD_G_AF\tGENEBE_ACMG_CLASS\n"
    "chr11\t2171856\tC\tT\tTH\tNM_1\tc.-70G>A\t\t5_prime_UTR_variant\tMODIFIER\t25\tPathogenic\t\tPathogenic\n"
    "chr11\t2171900\tC\tT\tTH\tNM_1\tc.-114G>A\t\t5_prime_UTR_variant\tMODIFIER\t12\tPathogenic\t\t\n"   # DP < 20
    "chr11\t2168614\tG\tA\tTH\tNM_1\tc.364C>T\tp.R122*\tstop_gained\tHIGH\t40\tPathogenic\t\t\n"   # in raw already
)


def _review(tmp_path, monkeypatch):
    monkeypatch.setattr(snv_review, "_candidate_bed_path", lambda: tmp_path / "missing.bed")
    raw = tmp_path / "raw.tsv"
    raw.write_text(RAW)
    post = tmp_path / "S-nckuh" / "08_postprocessing"
    post.mkdir(parents=True)
    options = dict(test_type="WES", output_path=post / "S-nckuh.snv_indel.review.tsv",
                   gpn_msa_db=tmp_path / "no-msa", gpn_star_dir=tmp_path / "no-star")
    return raw, post, options


def _rows(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_review_appends_retained_rescue_rows(tmp_path, monkeypatch):
    raw, post, options = _review(tmp_path, monkeypatch)
    review = snv_review.ensure_review_tsv(raw, **options)
    assert [r["POS"] for r in _rows(review)] == ["2168614"]
    rescue = post / "S-nckuh.flank_rescue.annotated.tsv"
    rescue.write_text(RESCUE)
    review = snv_review.ensure_review_tsv(raw, **options)   # new file → rebuild
    rows = _rows(review)
    assert [r["POS"] for r in rows] == ["2168614", "2171856"]   # DP 12 dropped, raw duplicate wins
    assert rows[1]["GENEBE_ACMG_CLASS"] == "Pathogenic"
    manifest = json.loads((post / "S-nckuh.snv_indel.review.tsv.source.json").read_text())
    assert manifest["flank_rescue"]["size"] == rescue.stat().st_size
    rescue.unlink()
    review = snv_review.ensure_review_tsv(raw, **options)   # removed → rebuild without it
    assert [r["POS"] for r in _rows(review)] == ["2168614"]
    assert "flank_rescue" not in json.loads((post / "S-nckuh.snv_indel.review.tsv.source.json").read_text())


def test_review_without_rescue_keeps_existing_manifest_valid(tmp_path, monkeypatch):
    raw, post, options = _review(tmp_path, monkeypatch)
    review = snv_review.ensure_review_tsv(raw, **options)
    before = review.stat().st_mtime_ns
    monkeypatch.setattr(snv_review, "_load_bed", lambda *_a: (_ for _ in ()).throw(AssertionError("rebuilt")))
    snv_review.ensure_review_tsv(raw, **options)
    assert review.stat().st_mtime_ns == before


def test_postprocess_batch_saves_rescue_annotations(tmp_path):
    spec = importlib.util.spec_from_file_location("postprocess_batch", ROOT / "scripts" / "postprocess_batch.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    post = tmp_path / "08"
    post.mkdir()
    work = post / ".flank_rescue.J.working.tsv"
    work.write_text(RESCUE)
    for name in ("clinvar_comparison.json", "litvar2_annotation.json"):
        (post / f"S-nckuh.flank_rescue.{name}").write_text("{}")
    module.save_rescue_annotations([
        {"sample": "S-nckuh", "work": post / "x", "post": post, "rescue_of": ""},
        {"sample": "S-nckuh.flank_rescue", "work": work, "post": post, "rescue_of": "S-nckuh"},
    ])
    assert (post / "S-nckuh.flank_rescue.annotated.tsv").read_text() == RESCUE
    assert not list(post.glob("S-nckuh.flank_rescue.*.json"))


def test_manifest_entry_keeps_rescue_of(tmp_path):
    spec = importlib.util.spec_from_file_location("postprocess_batch", ROOT / "scripts" / "postprocess_batch.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    post = tmp_path / "08"
    post.mkdir()
    for name in ("w1", "r1", "w2", "r2"):
        (post / name).write_text(RAW)
    manifest = tmp_path / "m.json"
    manifest.write_text(json.dumps({"samples": [
        {"sample": "S", "work_tsv": str(post / "w1"), "raw_tsv": str(post / "r1"), "post_dir": str(post), "seq_type": "WES"},
        {"sample": "S.flank_rescue", "work_tsv": str(post / "w2"), "raw_tsv": str(post / "r2"),
         "post_dir": str(post), "seq_type": "WES", "rescue_of": "S"},
    ]}))
    samples = module.load_samples(module.parse_args(["--manifest", str(manifest)]))
    assert [s["rescue_of"] for s in samples] == ["", "S"]


def test_mark_variants_and_review_path(tmp_path, monkeypatch):
    review = tmp_path / "S-nckuh.snv_indel.review.tsv"
    assert flank_rescue.review_rescue_path(review) == tmp_path / "S-nckuh.flank_rescue.annotated.tsv"
    assert flank_rescue.review_rescue_path(tmp_path / "other.tsv") is None
    path = tmp_path / "S-nckuh.flank_rescue.annotated.tsv"
    path.write_text(RESCUE)
    monkeypatch.setattr(flank_rescue, "sample_rows", lambda _sid: flank_rescue.read_rows(path))
    variants = {"chr11-2171856-C-T": {}, "chr11-1-A-G": {}}
    flank_rescue.mark_variants(variants, "S-nckuh")
    assert variants == {"chr11-2171856-C-T": {"flank_rescue": True}, "chr11-1-A-G": {}}


def test_worker_publishes_rescue_files():
    from app.workers import dragen_run
    assert flank_rescue.MANAGED_NAMES <= dragen_run.MANAGED_POSTPROCESSING_NAMES


def test_worker_rescue_runs_annotation_and_stages_08_files(tmp_path, monkeypatch):
    from app.workers import dragen_run
    jobs = tmp_path / "jobs"
    (jobs / "J").mkdir(parents=True)
    monkeypatch.setattr(dragen_run, "TERTIARY_JOBS_DIR", jobs)
    state = {}
    logged = []
    monkeypatch.setattr(dragen_run, "_update", lambda job_id, **kw: state.update(kw))
    monkeypatch.setattr(dragen_run, "_set_step", lambda *a, **k: None)
    monkeypatch.setattr(dragen_run, "_log", lambda msg="", **k: logged.append(msg))
    monkeypatch.setattr(dragen_run.dragen_jobs, "load_state", lambda job_id: state)
    monkeypatch.setattr(dragen_run, "_acquire_nextflow_cache_lock", lambda mode: None)
    monkeypatch.setattr(dragen_run, "_release_nextflow_cache_lock", lambda lock: None)
    monkeypatch.setattr(flank_rescue, "ensure_sites", lambda **k: {"clinvar_release": "2026-12-01", "pad": 100})
    monkeypatch.setattr(flank_rescue, "load_sites", lambda *a: {("chr11", 2171856, "C", "T"): {}})
    staging = tmp_path / "staging"

    def fake_call(*, source_sample_id, input_dir, out_dir, sites, log):
        called = source_sample_id == "A"
        return {"source_sample_id": source_sample_id, "called": int(called), "sites_tested": 1,
                "variants": [{"id": "chr11-2171856-C-T"}] if called else [], "seconds": {"total": 1}, "vcf": "x"}

    monkeypatch.setattr(flank_rescue, "call_sample", fake_call)
    runs = []

    def fake_run(cmd, *, label, cwd=None, **kw):
        assert kw.get("quiet") and kw.get("raw_log") == jobs / "J" / "postprocessing.log"
        runs.append(cmd)
        sheet = next(Path(p) for p in " ".join(cmd).split() if p.endswith("flank_rescue_samplesheet.csv"))
        rows = list(csv.DictReader(sheet.open()))
        assert [r["sample_id"] for r in rows] == ["A-flank-rescue"]
        out = staging / "A-flank-rescue" / "03_acmg"
        out.mkdir(parents=True)
        (out / "A-flank-rescue.snv_indel.acmg.tsv").write_text(RESCUE)

    monkeypatch.setattr(dragen_run, "_run", fake_run)
    samples = [
        {"sample_id": "A-nckuh", "source_sample_id": "A", "seq_type": "WES",
         "vcf_path": str(tmp_path / "b" / "A" / "04_snv_indel" / "A.ensemble.fixed.vcf.gz")},
        {"sample_id": "B-nckuh", "source_sample_id": "B", "seq_type": "WES",
         "vcf_path": str(tmp_path / "b" / "B" / "04_snv_indel" / "B.ensemble.fixed.vcf.gz")},
        {"sample_id": "C-nckuh", "source_sample_id": "C", "seq_type": "WGS",
         "vcf_path": str(tmp_path / "b" / "C" / "04_snv_indel" / "C.ensemble.fixed.vcf.gz")},
    ]
    progress = []
    result = dragen_run._run_flank_rescue(
        "J", samples=samples, mode="inhouse", staging_root=staging,
        nf_config=tmp_path / "nf.config", nf_work=tmp_path / "work", nf_launch=tmp_path / "launch",
        progress=lambda fraction, **extra: progress.append((fraction, extra)), expected_seconds=120.0)
    assert list(result) == ["A-nckuh"] and len(runs) == 1
    # Progress moves as each case finishes, through annotation, to the end.
    fractions = [f for f, _e in progress]
    assert fractions == sorted(fractions) and fractions[-1] == 1.0
    assert [e["flank_rescue_progress"]["done"] for _f, e in progress[:2]] == [1, 2]
    assert any(e["flank_rescue_progress"].get("annotating") for _f, e in progress)
    assert "--run_pgx false" in " ".join(runs[0]) and "--academic_dbnsfp true" in " ".join(runs[0])
    post_a = staging / "A" / "08_postprocessing"
    assert (post_a / "A-nckuh.flank_rescue.acmg.tsv").read_text() == RESCUE
    record = json.loads((post_a / "A-nckuh.flank_rescue.json").read_text())
    assert record["status"] == "annotated" and record["called"] == 1
    assert json.loads((staging / "B" / "08_postprocessing" / "B-nckuh.flank_rescue.json").read_text())["status"] == "no_variant"
    assert not (staging / "C").exists()                      # WGS: not eligible
    assert not (staging / "A-flank-rescue").exists()       # pseudo output removed
    assert set(state["flank_rescue"]) == {"A-nckuh", "B-nckuh"}
    # Compact job log: start / info / result per case, like other post-processing steps.
    a_lines = [line for line in logged if "sample=A-nckuh" in line]
    assert [line.split("status=")[1].split()[0] for line in a_lines] == ["start", "info", "annotated"]
    assert all(line.startswith("[postprocessing] ") and "step=flank-rescue" in line for line in logged)


def test_quiet_run_writes_tool_output_only_to_raw_log(tmp_path, monkeypatch):
    from app.workers import dragen_run
    logged = []
    monkeypatch.setattr(dragen_run, "_log", lambda msg="", **k: logged.append(msg))
    raw = tmp_path / "postprocessing.log"
    dragen_run._run(["bash", "-c", "echo hello"], label="X", raw_log=raw, quiet=True)
    assert "hello" in raw.read_text() and logged == []
    with pytest.raises(RuntimeError, match="ERROR: boom"):
        dragen_run._run(["bash", "-c", "echo 'ERROR: boom'; exit 3"], label="X", raw_log=raw, quiet=True)
    assert logged == []


def test_worker_rescue_failure_is_only_a_warning(tmp_path, monkeypatch):
    from app.workers import dragen_run
    state = {}
    monkeypatch.setattr(dragen_run, "TERTIARY_JOBS_DIR", tmp_path)
    monkeypatch.setattr(dragen_run, "_update", lambda job_id, **kw: state.update(kw))
    monkeypatch.setattr(dragen_run, "_set_step", lambda *a, **k: None)
    monkeypatch.setattr(dragen_run, "_log", lambda *a, **k: None)
    monkeypatch.setattr(dragen_run.dragen_jobs, "load_state", lambda job_id: state)

    def broken(**_k):
        raise FileNotFoundError("target BED not found")

    monkeypatch.setattr(flank_rescue, "ensure_sites", broken)
    sample = {"sample_id": "A-nckuh", "source_sample_id": "A", "seq_type": "WES", "vcf_path": "/x/A/04_snv_indel/v.gz"}
    assert dragen_run._run_flank_rescue("J", samples=[sample], mode="inhouse", staging_root=tmp_path,
                                          nf_config=tmp_path, nf_work=tmp_path, nf_launch=tmp_path) == {}
    assert any("位點清單" in w for w in state["annotation_warnings"])
    assert dragen_run._run_flank_rescue("J", samples=[sample], mode="dragen", staging_root=tmp_path,
                                          nf_config=tmp_path, nf_work=tmp_path, nf_launch=tmp_path) == {}


def test_stream_lines_reads_stdout_and_raises_on_failure():
    ok = [sys.executable, "-c", "print('a\\tb'); print('c')"]
    assert list(flank_rescue._stream_lines(ok)) == ["a\tb\n", "c\n"]
    bad = [sys.executable, "-c", "import sys; print('x'); sys.stderr.write('boom\\n'); sys.exit(3)"]
    with pytest.raises(RuntimeError, match="boom"):
        list(flank_rescue._stream_lines(bad))
