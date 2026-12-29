"""Gene-specific BS1 / PM2 thresholds from the gnomAD AF of each gene's ClinVar P/LP variants."""
import gzip
import json
import subprocess

from app.services.acmg_engine import Context, evaluate_variant, gene_af
from app.services.acmg_engine.engine import frequency_limits, gene_af_limit, load_rulebook
from app.services.acmg_engine.validation import RULE_VARIANTS, _gene_threshold, merge_rulebook

from test_acmg_engine import by_code, met, missense_row, refs

KEY = "chr1-1000-C-T"          # test_acmg_engine.row()'s variant


def _plp(n=12, top=(0.009, 0.006), rest=0.00001, stars=1, include_self=None):
    rows = [{"variant_key": f"chr1-{2000 + i}-A-G", "stars": stars, "af": af, "name": f"c.{i}A>G"}
            for i, af in enumerate(list(top) + [rest] * (n - len(top)))]
    if include_self is not None:
        rows.append({"variant_key": KEY, "stars": 2, "af": include_self, "name": "c.100C>T"})
    return rows


def _book(**params):
    return merge_rulebook(load_rulebook(), _gene_threshold(**params))


def _ctx(rows, moi=("XLR",)):
    return Context(moi=set(moi), refs=refs(gene_af={"GENE1": rows}))


def test_rulebook_v117_enables_gene_threshold():
    cfg = load_rulebook()["frequency"]["gene_threshold"]
    assert cfg["enabled"] is True and cfg["by_class"] == "3"
    assert cfg["classes"] == ["lof", "coding"] and cfg["pm2_ratio"] == 0.2 and cfg["exclude_genes"] == []


def test_disabled_keeps_inheritance_threshold():
    rb = merge_rulebook(load_rulebook(), RULE_VARIANTS["gene_af_off"])
    result = evaluate_variant(missense_row(GNOMAD_E_EAS_AF="0.00165"), _ctx(_plp()), rb)
    bs1 = met(result, "BS1")
    assert bs1 and "0.001（顯性／X 性聯）" in bs1[0]["reason"]


def test_g6pd_like_common_alleles_raise_bs1_and_explain_why_not_met():
    result = evaluate_variant(missense_row(GNOMAD_E_EAS_AF="0.00165"), _ctx(_plp()), _book())
    assert not met(result, "BS1")
    reason = by_code(result, "BS1")[0]["reason"]
    assert "≤ 0.006" in reason and "第 2 高" in reason and "12 個 ClinVar ≥1★" in reason
    # PM2 limit = 0.006 × 0.1 = 0.0006 < 0.00165
    pm2 = by_code(result, "PM2")[0]
    assert pm2["status"] == "not_met" and "× 0.1" in pm2["reason"]


def test_above_gene_threshold_still_bs1_with_gene_reason():
    result = evaluate_variant(missense_row(GNOMAD_E_EAS_AF="0.008"), _ctx(_plp()), _book())
    bs1 = met(result, "BS1")
    assert bs1 and "GENE1 已知致病變異頻率" in bs1[0]["reason"] and "0.006" in bs1[0]["reason"]


def test_pm2_ratio_one_gives_xlr_moderate():
    result = evaluate_variant(missense_row(GNOMAD_E_EAS_AF="0.00165"), _ctx(_plp()), _book(pm2_ratio=1.0))
    pm2 = met(result, "PM2")
    assert pm2 and pm2[0]["strength"] == "moderate" and "ACMG 2015" not in pm2[0]["reason"]


def test_variant_itself_is_left_out():
    # the scored variant is the most common P/LP: without leave-one-out it would set its own threshold
    rows = _plp(top=(0.0001, 0.00005), include_self=0.02)
    limit = gene_af_limit(_ctx(rows), _book(), "GENE1", KEY)
    assert limit["value"] == 0.00005 and limit["n"] == 12
    other = gene_af_limit(_ctx(rows), _book(), "GENE1", "chr9-1-A-C")
    assert other["value"] == 0.0001 and other["n"] == 13


def test_too_few_variants_or_stars_fall_back():
    assert gene_af_limit(_ctx(_plp(n=9)), _book(), "GENE1", KEY) is None
    assert gene_af_limit(_ctx(_plp(n=9)), _book(min_variants=5), "GENE1", KEY)["value"] == 0.006
    assert gene_af_limit(_ctx(_plp(stars=1)), _book(min_stars=2), "GENE1", KEY) is None
    assert gene_af_limit(_ctx(_plp()), _book(rank=1), "GENE1", KEY)["value"] == 0.009
    assert gene_af_limit(Context(moi={"AD"}, refs=refs()), _book(), "GENE1", KEY) is None   # table not loaded


def test_only_raise_keeps_default_when_gene_alleles_are_rare():
    rare = _plp(top=(0.00002, 0.00001))
    lim = frequency_limits(_ctx(rare, moi=("AR",)), _book(), "GENE1", KEY)
    assert (lim["bs1"], lim["bs1_source"]) == (0.005, "default")
    assert (lim["pm2"], lim["pm2_source"]) == (0.0002, "default")
    both = frequency_limits(_ctx(rare, moi=("AR",)), _book(only_raise=False), "GENE1", KEY)
    assert both["bs1"] == 0.00001 and both["bs1_source"] == "gene"
    assert both["pm2"] == 0.00001 * 0.1 and both["pm2_source"] == "gene"
    # dominant default PM2 is 5e-6 since v1.18: a gene reference of 1e-6 does not raise it,
    # one of 1e-5 (top allele 1e-4 × 0.1) does
    ad = frequency_limits(_ctx(rare, moi=("AD",)), _book(), "GENE1", KEY)
    assert ad["bs1_source"] == "default" and ad["pm2_source"] == "default" and ad["pm2"] == 5e-6
    higher = _plp(top=(0.0002, 0.0001))
    ad = frequency_limits(_ctx(higher, moi=("AD",)), _book(), "GENE1", KEY)
    assert ad["pm2_source"] == "gene" and ad["pm2"] == 0.0001 * 0.1


def test_vcep_threshold_comes_first(vcep_on):
    spec = {"svi": "GN1", "version": "1", "vcep": "X VCEP", "criteria": {},
            "thresholds": {"bs1": 0.0003, "pm2": 0.00001}}
    ctx = Context(moi={"XLR"}, refs=refs(gene_af={"GENE1": _plp()}, vcep_specs={"GENE1": spec}))
    lim = frequency_limits(ctx, dict(_book(), vcep={"enabled": True}), "GENE1", KEY)
    assert (lim["bs1"], lim["bs1_source"], lim["pm2"], lim["pm2_source"]) == (0.0003, "vcep", 0.00001, "vcep")


def test_cap_at_ba1():
    rows = _plp(top=(0.3, 0.2))
    assert gene_af_limit(_ctx(rows), _book(), "GENE1", KEY)["value"] == 0.05


# ── building gene_af.sqlite ─────────────────────────────────────────────────
SUMMARY_HEADER = ["#AlleleID", "Type", "Name", "GeneSymbol", "ClinicalSignificance", "ReviewStatus",
                  "Assembly", "Chromosome", "OriginSimple", "PositionVCF", "ReferenceAlleleVCF",
                  "AlternateAlleleVCF"]


def _summary(tmp_path, rows):
    path = tmp_path / "variant_summary.txt.gz"
    with gzip.open(path, "wt") as handle:
        handle.write("\t".join(SUMMARY_HEADER) + "\n")
        for r in rows:
            handle.write("\t".join(r) + "\n")
    return path


def _sv(name, gene, sig, status, chrom, pos, ref, alt, assembly="GRCh38", origin="germline"):
    return ["1", "single nucleotide variant", name, gene, sig, status, assembly, chrom, origin, pos, ref, alt]


ONE = "criteria provided, single submitter"
TWO = "criteria provided, multiple submitters, no conflicts"


def test_collect_plp_filters(tmp_path):
    path = _summary(tmp_path, [
        _sv("NM_000402.4(G6PD):c.1376G>T (p.Arg459Leu)", "G6PD", "Pathogenic", TWO, "X", "154532390", "C", "A"),
        _sv("NM_000402.4(G6PD):c.1376G>T (p.Arg459Leu)", "G6PD", "Pathogenic", TWO, "X", "154532390", "C", "A",
            assembly="GRCh37"),
        _sv("NM_1(G6PD):c.1A>G", "G6PD", "Pathogenic", "no assertion criteria provided", "X", "10", "A", "G"),
        _sv("NM_1(G6PD):c.2A>G", "G6PD", "Conflicting classifications of pathogenicity", ONE, "X", "11", "A", "G"),
        _sv("NM_1(G6PD):c.3A>G", "G6PD", "Likely pathogenic", ONE, "X", "12", "A", "G", origin="somatic"),
        _sv("NM_1(G6PD):c.4A>G", "G6PD", "Likely pathogenic", ONE, "X", "13", "A", "G"),
        _sv("NM_1(A):c.5A>G", "A;B", "Pathogenic", ONE, "1", "14", "A", "G"),          # gene from Name
        _sv("NM_1(G6PD):c.6del", "G6PD", "Pathogenic", ONE, "X", "15", "AT", "A"),
        _sv("NM_1(G6PD):c.7A>G", "G6PD", "Benign", TWO, "X", "16", "A", "G"),
    ])
    got = gene_af.collect_plp(path)
    assert set(got) == {"chrX-154532390-C-A", "chrX-13-A-G", "chr1-14-A-G", "chrX-15-AT-A"}
    assert got["chrX-154532390-C-A"]["stars"] == 2 and got["chrX-154532390-C-A"]["name"] == "c.1376G>T (p.Arg459Leu)"
    assert got["chr1-14-A-G"]["gene"] == "A"


def test_combine_uses_engine_scale():
    genome = {"af": 0.0001, "af_eas": 0.02, "af_grpmax": 0.02, "grpmax": "eas"}
    dbnsfp = [{"gnomAD_exomes:af": 0.0002, "gnomAD_exomes:af_eas": 0.004},
              {"gnomAD4.1_joint:af": 0.00015, "gnomAD4.1_joint:af_eas": 0.003, "gnomAD4.1_joint:af_grpmax": 0.005}]
    out = gene_af.combine(genome, dbnsfp)
    assert out["af"] == 0.004                       # genome East Asian AF is display-only for the engine
    assert out["af_eas"] == 0.02 and out["af_grpmax"] == 0.02 and out["grpmax"] == "eas"
    assert gene_af.combine(None, [{}])["af"] == 0.0


def test_dbnsfp_columns():
    header = ["chr", "pos(1-based)", "ref", "alt", "gnomAD4.1_joint_AF", "gnomAD4.1_joint_EAS_AF",
              "gnomAD4.1_joint_POPMAX_AF", "gnomAD4.1_joint_NFE_AF", "gnomAD_genomes_AF"]
    assert gene_af.dbnsfp_columns(header) == {"gnomAD4.1_joint:af": 4, "gnomAD4.1_joint:af_eas": 5,
                                              "gnomAD4.1_joint:af_grpmax": 6}


def test_build_and_read(tmp_path, monkeypatch):
    path = _summary(tmp_path, [
        _sv("NM_1(G6PD):c.1376G>T (p.Arg459Leu)", "G6PD", "Pathogenic", TWO, "X", "100", "C", "A"),
        _sv("NM_1(G6PD):c.1A>G", "G6PD", "Likely pathogenic", ONE, "X", "200", "A", "G"),
        _sv("NM_1(G6PD):c.2del", "G6PD", "Pathogenic", ONE, "X", "300", "AT", "A"),
    ])
    gdir = tmp_path / "gnomad"
    gdir.mkdir()
    (gdir / "gnomad.genomes.v4.1.sites.chrX.vcf.bgz").write_bytes(b"")
    dbn = tmp_path / "dbnsfp.gz"
    with gzip.open(dbn, "wt") as handle:
        handle.write("#chr\tpos(1-based)\tref\talt\tgnomAD_exomes_AF\tgnomAD_exomes_EAS_AF\n")
    calls = []

    def fake_run(cmd, **kwargs):
        calls.append(cmd)
        if cmd[0] == "bcftools":
            out = "chrX\t100\tC\tA\t0.0001\t0.01\t0.01\teas\nchrX\t300\tAT\tA\t0.00002\t.\t0.00004\tafr\n"
        elif cmd[:2] == ["tabix", "-l"]:
            out = "X\n"
        else:
            assert open(cmd[2]).read() == "X\t100\t100\nX\t200\t200\n"
            out = "X\t100\tC\tA\t0.0003\t0.009\nX\t200\tA\tG\t.\t0.0004\nX\t100\tC\tG\t0.5\t0.5\n"
        return subprocess.CompletedProcess(cmd, 0, out, "")

    monkeypatch.setattr(gene_af.subprocess, "run", fake_run)
    counts = gene_af.build_gene_af_db(tmp_path / "out", clinvar_summary=path, gnomad_dir=gdir, dbnsfp=[dbn],
                                      clinvar_release="2026-11", threads=1)
    assert counts["variants"] == 3 and counts["in_gnomad_genome"] == 2 and counts["in_dbnsfp"] == 2
    table = gene_af.GeneAfTable(tmp_path / "out" / gene_af.GENE_AF_DB_NAME)
    rows = table.gene("G6PD")
    assert [(r["variant_key"], r["af"], r["stars"]) for r in rows] == [
        ("chrX-100-C-A", 0.009, 2), ("chrX-200-A-G", 0.0004, 1), ("chrX-300-AT-A", 0.00002, 1)]
    assert rows[0]["name"] == "c.1376G>T (p.Arg459Leu)" and rows[0]["grpmax"] == "eas"
    assert table.signature()["clinvar_release"] == "2026-11"
    assert json.loads(table._conn.execute("SELECT value FROM meta WHERE key='counts'").fetchone()[0])["genes"] == 1


def test_sqlite_references_reads_gene_af(tmp_path, monkeypatch):
    from app.services.acmg_engine import ref_store
    test_build_and_read(tmp_path, monkeypatch)
    db = tmp_path / "out" / gene_af.GENE_AF_DB_NAME
    loaded = ref_store.SqliteReferences(None, gene_af_db=db)
    assert "gene_af" in loaded.available and "gene_af" in loaded.version
    assert loaded.gene_plp_af("G6PD")[0]["af"] == 0.009 and loaded.gene_plp_af("NOPE") == []
    assert ref_store.SqliteReferences(None).gene_plp_af("G6PD") is None


# ── v1.16: mixed-inheritance genes take the recessive VCEP thresholds ─────────
def test_vcep_mixed_inheritance_uses_recessive_thresholds(vcep_on):
    from app.services.acmg_engine.engine import _vcep_threshold
    spec = {"thresholds": {"ba1": 0.005, "ba1_ad": 0.001, "ba1_ar": 0.005, "bs1": 0.0002, "bs1_ad": 0.0002,
                           "bs1_ar": 0.003, "pm2": 2e-05, "pm2_ad": 2e-05, "pm2_ar": 7e-05}}
    assert _vcep_threshold(spec, "bs1", True, False) == 0.0002          # dominant only
    assert _vcep_threshold(spec, "bs1", False, True) == 0.003           # recessive only
    assert _vcep_threshold(spec, "bs1", False, False) == 0.003          # AD + AR (GJB2)
    assert _vcep_threshold(spec, "bs1", None, False) == 0.003           # unknown
    assert _vcep_threshold(spec, "pm2", False, False) == 7e-05
    assert _vcep_threshold({"thresholds": {"bs1": 0.001}}, "bs1", False, False) == 0.001
    gjb2 = Context(moi={"AD", "AR", "DD"}, refs=refs(vcep_specs={"GENE1": dict(spec, svi="GN005", vcep="HL VCEP",
                                                                                criteria={})}))
    result = evaluate_variant(missense_row(GNOMAD_E_EAS_AF="0.001"), gjb2)
    assert not met(result, "BS1")                                       # 0.1 % ≤ 0.3 %


# ── by_class: loss-of-function and other variants use their own class ─────────
def _flg_like():
    lof = [{"variant_key": f"chr1-{3000 + i}-C-T", "stars": 2, "af": af, "name": f"c.{i}C>T (p.Arg{i}Ter)",
            "lof": True} for i, af in enumerate([0.02, 0.015] + [0.0001] * 10)]
    other = [{"variant_key": f"chr1-{4000 + i}-A-G", "stars": 1, "af": 0.00001, "name": f"c.{i}A>G (p.Lys{i}Arg)",
              "lof": False} for i in range(3)]
    return lof + other


def test_by_class_keeps_bs1_for_missense_in_genes_with_common_truncating_alleles():
    ctx = _ctx(_flg_like(), moi=("AD",))
    missense = missense_row(GNOMAD_E_AF="0.008")
    assert not met(evaluate_variant(missense, ctx, _book()), "BS1")            # whole gene: 1.5 % lifts BS1
    assert met(evaluate_variant(missense, ctx, _book(by_class=True)), "BS1")   # 3 missense P/LP: default kept
    stop = missense_row(GNOMAD_E_AF="0.008", CONSEQUENCE="stop_gained", HGVS_P="ENSP1:p.Arg34Ter")
    limit = gene_af_limit(ctx, _book(by_class=True), "GENE1", KEY, stop)
    assert limit["lof"] is True and limit["value"] == 0.015 and limit["n"] == 12
    bs1 = by_code(evaluate_variant(stop, ctx, _book(by_class=True)), "BS1")[0]
    assert bs1["status"] == "not_met" and "功能喪失型" in bs1["reason"]


def test_name_is_lof():
    assert gene_af.name_is_lof("c.1376G>T (p.Arg459Leu)") is False
    assert gene_af.name_is_lof("c.35del (p.Gly12fs)") is True
    assert gene_af.name_is_lof("c.408C>A (p.Tyr136Ter)") is True
    assert gene_af.name_is_lof("c.1006+1G>A") is True
    assert gene_af.name_is_lof("") is False


# ── by_class "3": protein-changing and noncoding / synonymous separately ──────
def test_name_kind():
    assert gene_af.name_kind("c.1376G>T (p.Arg459Leu)") == "coding"
    assert gene_af.name_kind("c.1507_1509del (p.Phe508del)") == "coding"
    assert gene_af.name_kind("c.35del (p.Gly12fs)") == "lof"
    assert gene_af.name_kind("c.1006+1G>A") == "lof"
    assert gene_af.name_kind("c.123C>T (p.Gly41=)") == "noncoding"
    assert gene_af.name_kind("c.-22G>T") == "noncoding"
    assert gene_af.name_kind("c.1210-12T>C") == "noncoding"


def test_three_classes_keep_defaults_for_synonymous():
    rows = [dict(r, kind="coding") for r in _plp(top=(0.009, 0.006))] + [
        {"variant_key": "chr1-9000-A-G", "stars": 2, "af": 0.02, "name": "c.9A>G (p.Gly3=)", "kind": "noncoding"}]
    ctx = _ctx(rows, moi=("AD",))
    book = _book(by_class="3")
    missense = gene_af_limit(ctx, book, "GENE1", KEY, missense_row())
    assert missense["lof"] == "coding" and missense["value"] == 0.006
    syn = missense_row(CONSEQUENCE="synonymous_variant", HGVS_P="ENSP1:p.Arg34=")
    assert gene_af_limit(ctx, book, "GENE1", KEY, syn) is None             # 1 noncoding P/LP: default kept
    lim = frequency_limits(ctx, book, "GENE1", KEY, row=syn)
    assert lim["pm2_source"] == "default" and lim["bs1_source"] == "default"
    # a table without classes falls back to the whole gene
    plain = _ctx(_plp(), moi=("AD",))
    assert gene_af_limit(plain, book, "GENE1", KEY, syn)["value"] == 0.006


def test_classes_and_exclude_genes():
    rows = [dict(r, kind="noncoding") for r in _plp(top=(0.009, 0.006))]
    ctx = _ctx(rows, moi=("AR",))
    syn = missense_row(CONSEQUENCE="synonymous_variant", HGVS_P="ENSP1:p.Arg34=")
    assert gene_af_limit(ctx, _book(by_class="3"), "GENE1", KEY, syn)["value"] == 0.006
    book = _book(by_class="3", classes=["lof", "coding"])
    assert gene_af_limit(ctx, book, "GENE1", KEY, syn) is None
    assert frequency_limits(ctx, book, "GENE1", KEY, row=syn)["bs1_source"] == "default"
    coding = _ctx([dict(r, kind="coding") for r in _plp(top=(0.009, 0.006))], moi=("AR",))
    assert gene_af_limit(coding, book, "GENE1", KEY, missense_row())["value"] == 0.006
    assert gene_af_limit(coding, _book(exclude_genes=["GENE1"]), "GENE1", KEY, missense_row()) is None
