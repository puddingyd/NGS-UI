"""Recessive-gene PM2 Supporting band (v10.129, off) and gnomAD 2.1.1 fallback (on from v1.20).

Origin: NPHP3 c.2369T>C, max AF 0.028 % from gnomAD 2.1.1 exome East Asian
(5 / 17,692) — above the 0.02 % recessive PM2 limit."""
from app.services.acmg_engine import Context, StaticReferences, evaluate_variant, pm2_clinvar
from app.services.acmg_engine.engine import _frequency, frequency_limits, load_rulebook
from app.services.acmg_engine.validation import RULE_VARIANTS, _frequency_decision, merge_rulebook

from test_acmg_engine import by_code, missense_row, refs

KEY = "chr1-1000-C-T"
NPHP3_AF = "0.00028261"


def _book(name):
    return merge_rulebook(load_rulebook(), RULE_VARIANTS[name])


def _plp(n=6, top=(0.00031, 0.0003), rest=0.00001):
    return [{"variant_key": f"chr1-{2000 + i}-A-G", "stars": 1, "af": af, "name": f"c.{i}A>G",
             "kind": "lof" if i % 2 else "coding"}
            for i, af in enumerate(list(top) + [rest] * (n - len(top)))]


def _ctx(moi=("AR",), rows=None):
    return Context(moi=set(moi), refs=refs(gene_af={"GENE1": rows if rows is not None else _plp()}))


def _pm2(result):
    return by_code(result, "PM2")[0]


def test_current_rule_keeps_recessive_limit_and_names_the_source():
    result = evaluate_variant(missense_row(GNOMAD_E_EAS_AF_DBNSFP=NPHP3_AF), _ctx())
    pm2 = _pm2(result)
    assert pm2["status"] == "not_met"
    assert "0.00028（gnomAD 2.1.1 外顯子東亞）" in pm2["reason"] or "gnomAD 2.1.1 外顯子東亞" in pm2["reason"]
    assert "（隱性遺傳）" in pm2["reason"]
    assert "recessive_supporting" not in load_rulebook()["frequency"]


def test_flat_band_gives_supporting_above_recessive_limit():
    result = evaluate_variant(missense_row(GNOMAD_E_EAS_AF_DBNSFP=NPHP3_AF), _ctx(), _book("pm2_rec_5e-4"))
    pm2 = _pm2(result)
    assert pm2["status"] == "met" and pm2["strength"] == "supporting"
    assert "> 0.0002" in pm2["reason"] and "隱性遺傳 Supporting 上限" in pm2["reason"]
    # at or below 0.02 % it stays Moderate
    low = evaluate_variant(missense_row(GNOMAD_E_EAS_AF_DBNSFP="0.00015"), _ctx(), _book("pm2_rec_5e-4"))
    assert _pm2(low)["strength"] == "moderate"
    # above the band: not met
    high = evaluate_variant(missense_row(GNOMAD_E_EAS_AF_DBNSFP="0.0006"), _ctx(), _book("pm2_rec_5e-4"))
    assert _pm2(high)["status"] == "not_met"


def test_gene_band_uses_known_plp_of_any_class():
    book = _book("pm2_rec_gene_x1")
    limits = frequency_limits(_ctx(), book, "GENE1", KEY, row=missense_row())
    assert limits["pm2"] == 0.0002 and abs(limits["pm2_supporting"] - 0.0003) < 1e-12
    assert "第 2 高" in limits["pm2_supporting_from"]
    result = evaluate_variant(missense_row(GNOMAD_E_EAS_AF_DBNSFP=NPHP3_AF), _ctx(), book)
    assert _pm2(result)["strength"] == "supporting" and "GENE1 已知致病變異頻率" in _pm2(result)["reason"]
    # too few P/LP: no band
    few = frequency_limits(_ctx(rows=_plp(n=3)), book, "GENE1", KEY, row=missense_row())
    assert "pm2_supporting" not in few
    # x0.5: 0.00015 is below the 0.02 % limit, so no band
    half = frequency_limits(_ctx(), _book("pm2_rec_gene_x0.5"), "GENE1", KEY, row=missense_row())
    assert "pm2_supporting" not in half


def test_band_only_for_recessive_only_genes():
    book = _book("pm2_rec_1e-3")
    for moi in (("AD",), ("AD", "AR"), ("XLR",)):
        assert "pm2_supporting" not in frequency_limits(_ctx(moi=moi), book, "GENE1", KEY, row=missense_row())
    assert frequency_limits(_ctx(), book, "GENE1", KEY, row=missense_row())["pm2_supporting"] == 0.001


def test_band_never_above_bs1():
    book = merge_rulebook(load_rulebook(), {"frequency": {"recessive_supporting": {"enabled": True, "max": 0.01,
                                                                                    "cap": None}}})
    limits = frequency_limits(_ctx(), book, "GENE1", KEY, row=missense_row())
    assert limits["pm2_supporting"] == limits["bs1"] == 0.005


def test_v2_fallback_uses_gnomad_41_when_present():
    rb = _book("af_v2_fallback")
    row = missense_row(GNOMAD_E_EAS_AF_DBNSFP=NPHP3_AF, GNOMAD_E_EAS_AF="0.00011", GNOMAD41_JOINT_EAS_AF="0.0001")
    assert _frequency(row, _book("af_v2_all"))["max_af"] == 0.00028261
    assert _frequency(row, load_rulebook())["max_af"] == 0.00011   # v1.20: on in the rulebook
    freq = _frequency(row, rb)
    assert freq["max_af"] == 0.00011 and freq["max_source"] == "GNOMAD_E_EAS_AF"
    result = evaluate_variant(row, _ctx(), rb)
    assert _pm2(result)["status"] == "met" and _pm2(result)["strength"] == "moderate"
    # only gnomAD 2.1.1 has a value: it still counts
    only_v2 = _frequency(missense_row(GNOMAD_E_EAS_AF_DBNSFP=NPHP3_AF), rb)
    assert only_v2["max_af"] == 0.00028261


def test_frequency_decision_sees_the_band():
    ctx = _ctx()
    base = _frequency_decision(frequency_limits(ctx, load_rulebook(), "GENE1", KEY, row=missense_row()), 0.00028)
    band = _frequency_decision(frequency_limits(ctx, _book("pm2_rec_5e-4"), "GENE1", KEY, row=missense_row()),
                               0.00028)
    assert base != band and band[2] is True


def test_pm2_clinvar_recessive_mode():
    def rec(key, gene, label, af, af_v4=None):
        return {"variant_key": key, "gene": gene, "label": label, "af": af, "af_v4": af if af_v4 is None else af_v4,
                "name": "c.1C>T (p.Arg1Trp)", "stars": 2}

    records = {r["variant_key"]: r for r in [
        rec("chr1-1-C-T", "REC", "P", 0.00028, af_v4=0.00011),   # band; v4-first: Moderate range
        rec("chr1-2-C-T", "REC", "B", 0.0008),                    # band 1e-3 only
        rec("chr1-3-C-T", "DOM", "P", 0.0),                       # dominant: skipped
    ]}
    moi = {"REC": {"AR"}, "DOM": {"AD"}}
    base = load_rulebook()
    books = {"current": base, "pm2_rec_5e-4": _book("pm2_rec_5e-4"), "pm2_rec_1e-3": _book("pm2_rec_1e-3"),
             "af_v2_fallback": _book("af_v2_fallback")}
    result = pm2_clinvar.evaluate(records, books, StaticReferences(), moi.get, "recessive")
    assert result["skipped"] == {"not_recessive": 1}
    pm2 = {v["variant_key"]: v["pm2"] for v in result["variants"]}
    # v1.20 rulebook already uses gnomAD 4.1 first
    assert pm2["chr1-1-C-T"] == {"current": True, "pm2_rec_5e-4": True, "pm2_rec_1e-3": True,
                                 "af_v2_fallback": True}
    assert pm2["chr1-2-C-T"] == {"current": False, "pm2_rec_5e-4": False, "pm2_rec_1e-3": True,
                                 "af_v2_fallback": False}
    summary = pm2_clinvar.summarise(result["variants"], books, set())
    assert summary["bins"]["≤5e-4"]["p"] == 1 and summary["bins"]["≤1e-3"]["b"] == 1
    text = pm2_clinvar.render(summary, {"generated": "t", "genes": 1, "inheritance": "recessive"})
    assert "隱性基因" in text and "印記基因" not in text


def test_v2_fallback_pm2_scope_keeps_bs1_on_all_sources():
    """fallback_scope "pm2" (v10.130): PM2 uses gnomAD 4.1 first, BA1 / BS1 still take gnomAD 2.1.1."""
    rb = _book("af_v2_fallback_pm2")
    # gnomAD 2.1.1 East Asian 0.6 % (BS1 for a recessive gene), gnomAD 4.1 0.01 %
    common = missense_row(GNOMAD_E_EAS_AF_DBNSFP="0.006", GNOMAD_E_EAS_AF="0.0001")
    both = evaluate_variant(common, _ctx(), _book("af_v2_fallback"))
    assert by_code(both, "BS1") == [] or by_code(both, "BS1")[0]["status"] != "met"
    scoped = evaluate_variant(common, _ctx(), rb)
    assert by_code(scoped, "BS1")[0]["status"] == "met"
    assert _pm2(scoped)["status"] == "not_met"                 # BS1 blocks PM2
    assert scoped["frequency"]["max_af"] == 0.006 and scoped["frequency"]["pm2_max_af"] == 0.0001
    # the NPHP3 case: PM2 Moderate from gnomAD 4.1, reason names that source
    row = missense_row(GNOMAD_E_EAS_AF_DBNSFP=NPHP3_AF, GNOMAD_E_EAS_AF="0.00011")
    result = evaluate_variant(row, _ctx(), rb)
    assert _pm2(result)["status"] == "met" and _pm2(result)["strength"] == "moderate"
    assert "gnomAD 4.1 外顯子東亞" in _pm2(result)["reason"]
    # default rules: no pm2_max_af in the result
    assert "pm2_max_af" not in evaluate_variant(row, _ctx())["frequency"]


def test_frequency_decision_with_separate_pm2_af():
    limits = frequency_limits(_ctx(), load_rulebook(), "GENE1", KEY, row=missense_row())
    assert _frequency_decision(limits, 0.00028) == (False, False, False)
    assert _frequency_decision(limits, 0.00028, 0.00011) == (False, True, False)


def test_pm2_clinvar_pm2_scope_uses_full_af_for_bs1():
    rb = _book("af_v2_fallback_pm2")
    limits = {"bs1": 0.005, "pm2": 0.0002}
    common = {"af": 0.006, "af_v4": 0.0001}
    assert pm2_clinvar.pm2_met(common, limits, {}, _book("af_v2_fallback")) is True
    assert pm2_clinvar.pm2_met(common, limits, {}, rb) is False
    assert pm2_clinvar.pm2_met({"af": 0.00028, "af_v4": 0.00011}, limits, {}, rb) is True


def test_v2_by_population_keeps_east_asian_without_a_41_east_asian_af():
    """fallback_sources as a mapping (v10.130): 2.1.1 East Asian is dropped only when
    gnomAD 4.1 has an East Asian AF; a 4.1 genome overall AF alone does not drop it."""
    rb = _book("af_v2_by_pop")
    overall_only = missense_row(GNOMAD_E_EAS_AF_DBNSFP="0.006", GNOMAD_G_AF="0.0001")
    assert _frequency(overall_only, _book("af_v2_fallback"))["max_af"] == 0.0001
    assert _frequency(overall_only, rb)["max_af"] == 0.006
    with_eas = missense_row(GNOMAD_E_EAS_AF_DBNSFP=NPHP3_AF, GNOMAD_E_EAS_AF="0.00011",
                            GNOMAD_E_AF_DBNSFP="0.00002", GNOMAD_G_AF="0.00003")
    freq = _frequency(with_eas, rb)
    assert freq["max_af"] == 0.00011 and "GNOMAD_E_AF_DBNSFP" not in freq["sources"]
    result = evaluate_variant(with_eas, _ctx(), _book("af_v2_by_pop_pm2"))
    assert _pm2(result)["strength"] == "moderate"


def test_gene_af_combine_by_population():
    from app.services.acmg_engine import gene_af
    genome = {"af": 0.0001, "af_eas": 0.0004}
    v2_only_eas = [{"gnomAD_exomes:af": 0.00002, "gnomAD_exomes:af_eas": 0.006}]
    out = gene_af.combine(genome, v2_only_eas)
    assert out["af"] == 0.006 and out["af_v4"] == 0.0001 and out["af_v4_pop"] == 0.006
    joint = v2_only_eas + [{"gnomAD4.1_joint:af": 0.00005, "gnomAD4.1_joint:af_eas": 0.0002}]
    assert gene_af.combine(genome, joint)["af_v4_pop"] == 0.0002
    rb = _book("af_v2_by_pop_pm2")
    rec = {"af": 0.00028, "af_v4": 0.0001, "af_v4_pop": 0.00025}
    assert pm2_clinvar.pm2_met(rec, {"bs1": 0.005, "pm2": 0.0002}, {}, rb) is False
    assert pm2_clinvar.pm2_met(rec, {"bs1": 0.005, "pm2": 0.0002}, {}, _book("af_v2_fallback_pm2")) is True


def test_v120_rulebook_uses_gnomad_41_first_for_every_frequency_rule():
    """v1.20 (user decision): BA1 / BS1 / PM2 all use gnomAD 4.1 first, no PM2-only scope."""
    rb = load_rulebook()
    freq = rb["frequency"]
    assert rb["version"] == "ngsui-acmg-v1.20"
    assert freq["fallback_sources"] == ["GNOMAD_E_AF_DBNSFP", "GNOMAD_E_EAS_AF_DBNSFP"]
    assert (freq.get("fallback_scope") or "all") == "all"
    # NPHP3 c.2369T>C: gnomAD 4.1 East Asian 0.011 % -> PM2_Moderate
    row = missense_row(GNOMAD_E_EAS_AF_DBNSFP=NPHP3_AF, GNOMAD_E_EAS_AF="0.00011")
    pm2 = _pm2(evaluate_variant(row, _ctx(), rb))
    assert pm2["status"] == "met" and pm2["strength"] == "moderate"
    # BS1 also ignores a higher gnomAD 2.1.1 value when gnomAD 4.1 has one
    common = missense_row(GNOMAD_E_EAS_AF_DBNSFP="0.006", GNOMAD_E_EAS_AF="0.0001")
    def bs1(book):
        return [c["status"] for c in by_code(evaluate_variant(common, _ctx(), book), "BS1")]
    assert "met" not in bs1(rb)
    assert "met" in bs1(_book("af_v2_all"))
