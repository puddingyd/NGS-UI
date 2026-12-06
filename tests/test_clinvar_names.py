"""ClinVar names for variants without a VEP HGVSc, and gene-less default transcripts."""
from __future__ import annotations

import gzip
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "backend"))

from app.adapters import snv_tsv  # noqa: E402
from app.services import clinvar_names  # noqa: E402

SUMMARY = (
    "#AlleleID\tType\tName\tGeneID\tGeneSymbol\tVariationID\tAssembly\n"
    "1\tsingle nucleotide variant\tNM_199292.3(TH):c.-70G>A\t7054\tTH\t526213\tGRCh37\n"
    "1\tsingle nucleotide variant\tNM_199292.3(TH):c.-70G>A\t7054\tTH\t526213\tGRCh38\n"
    "2\tsingle nucleotide variant\tNM_000001.1(AAA):c.*25C>T\t1\tAAA\t2\tGRCh38\n"
    "3\tsingle nucleotide variant\tNM_000001.1(AAA):c.100C>T (p.Arg34Ter)\t1\tAAA\t3\tGRCh38\n"
    "4\tcopy number loss\tGRCh38/hg38 1p36(chr1:1-2)x1\t-\t-\t4\tGRCh38\n"
)

COLS = ["CHROM", "POS", "REF", "ALT", "GENE", "TRANSCRIPT", "HGVS_C", "HGVS_P", "CONSEQUENCE", "IMPACT",
        "DP_DV", "ZYGOSITY", "CALLERS", "CLINVAR_SIG", "CLINVAR_STARS", "CLINVAR_VARIATION_ID", "ACMG_CRITERIA"]


def _tsv(path, rows):
    lines = ["\t".join(COLS)] + ["\t".join(str(r.get(c, "")) for c in COLS) for r in rows]
    path.write_text("\n".join(lines) + "\n")


TH_ROWS = [
    # Same variant: upstream of TH, intronic in an unnamed lncRNA (VEP gene ".").
    {"CHROM": "chr11", "POS": 2171856, "REF": "C", "ALT": "T", "GENE": "TH", "TRANSCRIPT": "ENST00000352909",
     "HGVS_C": ".", "CONSEQUENCE": "upstream_gene_variant", "IMPACT": "MODIFIER", "DP_DV": 57,
     "ZYGOSITY": "het", "CALLERS": "DV+HC", "CLINVAR_SIG": "Pathogenic/Likely_pathogenic",
     "CLINVAR_STARS": 2, "CLINVAR_VARIATION_ID": "526213", "ACMG_CRITERIA": "."},
    {"CHROM": "chr11", "POS": 2171856, "REF": "C", "ALT": "T", "GENE": ".", "TRANSCRIPT": "ENST00000729705",
     "HGVS_C": "ENST00000729705.1:n.321-2129C>T", "CONSEQUENCE": "intron_variant&non_coding_transcript_variant",
     "IMPACT": "MODIFIER", "DP_DV": 57, "ZYGOSITY": "het", "CALLERS": "DV+HC",
     "CLINVAR_SIG": "Pathogenic/Likely_pathogenic", "CLINVAR_STARS": 2,
     "CLINVAR_VARIATION_ID": "526213", "ACMG_CRITERIA": "."},
]


def test_gene_less_row_is_never_the_default(tmp_path):
    for order in (TH_ROWS, TH_ROWS[::-1]):
        path = tmp_path / "s.tsv"
        _tsv(path, order)
        variants, categories = snv_tsv.load_snv_tsv(path, test_type="WES")
        v = variants["chr11-2171856-C-T"]
        assert v["gene_symbol"] == "TH" and v["Consequence"] == "upstream_gene_variant"
        assert "chr11-2171856-C-T" in categories["1A"]
        assert len(v["transcript_options"]) == 2


def test_build_and_lookup_keeps_only_upstream_downstream_names(tmp_path, monkeypatch):
    summary = tmp_path / "variant_summary.txt.gz"
    with gzip.open(summary, "wt") as handle:
        handle.write(SUMMARY)
    db = tmp_path / "names.sqlite"
    monkeypatch.setenv("NGS_UI_CLINVAR_NAMES_DB", str(db))
    assert clinvar_names.build(summary)["names"] == 2
    assert clinvar_names.is_current(summary)
    assert clinvar_names.lookup(["526213", "2", "3", "", "."]) == {
        "526213": ("NM_199292.3", "TH", "c.-70G>A"), "2": ("NM_000001.1", "AAA", "c.*25C>T")}


def test_fill_missing_hgvs_uses_the_clinvar_name(tmp_path, monkeypatch):
    summary = tmp_path / "variant_summary.txt.gz"
    with gzip.open(summary, "wt") as handle:
        handle.write(SUMMARY)
    monkeypatch.setenv("NGS_UI_CLINVAR_NAMES_DB", str(tmp_path / "names.sqlite"))
    clinvar_names.build(summary)
    path = tmp_path / "s.tsv"
    _tsv(path, TH_ROWS + [dict(TH_ROWS[0], POS=2168614, HGVS_C="ENST00000352909.8:c.364C>T",
                               CONSEQUENCE="stop_gained", IMPACT="HIGH")])
    variants, _ = snv_tsv.load_snv_tsv(path, test_type="WES")
    assert clinvar_names.fill_missing_hgvs(variants) == 1
    v = variants["chr11-2171856-C-T"]
    assert v["HGVS"] == "TH:NM_199292.3:c.-70G>A" and v["HGVS_C"] == "NM_199292.3:c.-70G>A"
    assert v["hgvs_from_clinvar"] is True
    default = next(o for o in v["transcript_options"] if o["key"] == v["selected_transcript_key"])
    assert default["HGVS"] == "TH:NM_199292.3:c.-70G>A"
    lnc = next(o for o in v["transcript_options"] if o["key"] != v["selected_transcript_key"])
    assert lnc["HGVS_C"].endswith("n.321-2129C>T")                      # VEP c./n. kept
    assert "c.364C>T" in variants["chr11-2168614-C-T"]["HGVS"]          # VEP c. never replaced


def test_missing_table_changes_nothing(tmp_path, monkeypatch):
    monkeypatch.setenv("NGS_UI_CLINVAR_NAMES_DB", str(tmp_path / "none.sqlite"))
    variants = {"x": {"HGVS_C": ".", "clinvar_variation_id": "526213"}}
    assert clinvar_names.fill_missing_hgvs(variants) == 0 and variants["x"]["HGVS_C"] == "."


GTF = "\n".join("\t".join(f) for f in [
    # TH-like minus-strand transcript: 5′UTR = 2171815-2171787 (29 nt).
    ["chr11", "Ensembl", "transcript", "2163929", "2171815", ".", "-", ".",
     'gene_id "ENSG1"; transcript_id "ENST00000352909.8"; gene_name "TH"; db_xref "RefSeq:NM_000360.4";'],
    ["chr11", "Ensembl", "exon", "2171700", "2171815", ".", "-", ".", 'transcript_id "ENST00000352909.8";'],
    ["chr11", "Ensembl", "CDS", "2171700", "2171786", ".", "-", "0", 'transcript_id "ENST00000352909.8";'],
    ["chr11", "Ensembl", "exon", "2163929", "2164100", ".", "-", ".", 'transcript_id "ENST00000352909.8";'],
    ["chr11", "Ensembl", "CDS", "2164050", "2164100", ".", "-", "0", 'transcript_id "ENST00000352909.8";'],
    ["chr11", "Ensembl", "stop_codon", "2164047", "2164049", ".", "-", "0", 'transcript_id "ENST00000352909.8";'],
    # Plus strand: 3′UTR 1091-1100 (10 nt) after a stop codon at 1088-1090.
    ["chr1", "Ensembl", "transcript", "1000", "1100", ".", "+", ".",
     'transcript_id "ENST00000000001.1"; gene_name "AAA";'],
    ["chr1", "Ensembl", "exon", "1000", "1100", ".", "+", ".", 'transcript_id "ENST00000000001.1";'],
    ["chr1", "Ensembl", "CDS", "1005", "1087", ".", "+", "0", 'transcript_id "ENST00000000001.1";'],
    ["chr1", "Ensembl", "stop_codon", "1088", "1090", ".", "+", "0", 'transcript_id "ENST00000000001.1";'],
]) + "\n"

GENOMIC_ONLY = SUMMARY.replace("NM_199292.3(TH):c.-70G>A", "NC_000011.10:g.2171856C>T")


def _build_with_gtf(tmp_path, monkeypatch, summary_text):
    summary = tmp_path / "variant_summary.txt.gz"
    with gzip.open(summary, "wt") as handle:
        handle.write(summary_text)
    gtf = tmp_path / "MANE.GRCh38.v1.4.ensembl_genomic.gtf.gz"
    with gzip.open(gtf, "wt") as handle:
        handle.write(GTF)
    monkeypatch.setenv("NGS_UI_CLINVAR_NAMES_DB", str(tmp_path / "names.sqlite"))
    result = clinvar_names.build(summary, mane_gtf=gtf)
    return summary, gtf, result


def test_mane_structure_and_flank_numbering(tmp_path, monkeypatch):
    summary, gtf, result = _build_with_gtf(tmp_path, monkeypatch, GENOMIC_ONLY)
    assert result["mane_transcripts"] == 2
    assert clinvar_names.is_current(summary, mane_gtf=gtf) and not clinvar_names.is_current(summary)
    tx = clinvar_names.mane_transcripts(["ENST00000352909.8", "ENST00000000001"])
    th, aaa = tx["ENST00000352909"], tx["ENST00000000001"]
    assert (th["utr5"], th["utr3"], th["nm"], th["chrom"]) == (29, 2164046 - 2163929 + 1, "NM_000360.4", "11")
    assert (aaa["utr5"], aaa["utr3"]) == (5, 10)
    assert clinvar_names.flank_hgvs_c(th, 2171856, "C", "T") == "c.-70G>A"
    assert clinvar_names.flank_hgvs_c(aaa, 999, "A", "G") == "c.-6A>G"
    assert clinvar_names.flank_hgvs_c(aaa, 1103, "C", "T") == "c.*13C>T"
    assert clinvar_names.flank_hgvs_c(aaa, 1050, "C", "T") is None      # inside the transcript
    assert clinvar_names.flank_hgvs_c(aaa, 1103, "CA", "C") is None     # substitutions only


def test_genomic_only_clinvar_name_uses_the_mane_computation(tmp_path, monkeypatch):
    _build_with_gtf(tmp_path, monkeypatch, GENOMIC_ONLY)
    path = tmp_path / "s.tsv"
    _tsv(path, TH_ROWS + [dict(TH_ROWS[0], POS=2171900, CLINVAR_VARIATION_ID="", CLINVAR_SIG="")])
    variants, _ = snv_tsv.load_snv_tsv(path, test_type="WES")
    variants["chr11-2171856-C-T"]["refseq_transcript"] = "NM_000360.4"
    assert clinvar_names.fill_missing_hgvs(variants) == 1
    v = variants["chr11-2171856-C-T"]
    assert v["HGVS"] == "TH:NM_000360.4:c.-70G>A" and v["hgvs_source"] == "mane"
    assert v["hgvs_from_clinvar"] is False
    assert variants["chr11-2171900-C-T"]["HGVS_C"] in ("", ".")          # no ClinVar record: untouched
