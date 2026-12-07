"""v10.113: dominant-gene PM2 limit (B), imprinted genes (C) and PS4 ClinVar strength by count (D).

v1.18 (v10.115) turned B (5e-6) and D (1/3/6) on and left C off.  The tests
build each validation variant on top of the previous rules (B and D off)."""
from app.services.acmg_engine import Context, evaluate_variant
from app.services.acmg_engine import validation as V
from app.services.acmg_engine.engine import clinvar_ps4_strength, frequency_limits, imprinted_limit, load_rulebook

from test_acmg_engine import by_code, met, missense_row, refs


_OFF = V.merge_rulebook(V.merge_rulebook(load_rulebook(), V.RULE_VARIANTS["pm2_ad_off"]),
                        V.RULE_VARIANTS["ps4_cv_off"])


def _book(name):
    return V.merge_rulebook(_OFF, V.RULE_VARIANTS[name])


def _pm2(result):
    return by_code(result, "PM2")[0]


def test_v118_defaults():
    rb = load_rulebook()
    assert rb["version"] == "ngsui-acmg-v1.18"
    assert rb["frequency"]["pm2_ad_like_max"] == 5e-6
    assert rb["frequency"]["imprinted"]["enabled"] is False
    assert rb["ps4"]["clinvar_strength_by_count"] == [[6, "strong"], [3, "moderate"], [1, "supporting"]]
    assert imprinted_limit(rb, "MAGEL2") is None
    # MAGEL2 c.1996dup (gnomAD 4.222e-6, ClinVar 190122) now gets PM2 and hence PS4
    row = missense_row(GENE="MAGEL2", GNOMAD_E_AF="0.000004222", CLINVAR_VARIATION_ID="190122")
    data = refs(clinvar_cases={"190122": {"submitters": 7, "individuals": 9}}, probands={})
    r = evaluate_variant(row, Context(moi={"AD"}, refs=data))
    assert met(r, "PM2")[0]["strength"] == "supporting"
    assert met(r, "PS4")[0]["strength"] == "strong"
    above = evaluate_variant(missense_row(GENE="MAGEL2", GNOMAD_E_AF="0.000006"), Context(moi={"AD"}, refs=refs()))
    assert _pm2(above)["status"] == "not_met"
    # the previous rules (B and D off)
    old = evaluate_variant(row, Context(moi={"AD"}, refs=data), _OFF)
    assert _pm2(old)["status"] == "not_met" and "> 0.0" in _pm2(old)["reason"] and not met(old, "PS4")


def test_b_small_dominant_limit_gives_pm2_supporting():
    row = missense_row(GNOMAD_E_AF="0.000004")
    r = evaluate_variant(row, Context(moi={"AD"}, refs=refs()), _book("pm2_ad5e-06"))
    assert met(r, "PM2")[0]["strength"] == "supporting"
    above = evaluate_variant(missense_row(GNOMAD_E_AF="0.000006"), Context(moi={"AD"}, refs=refs()),
                             _book("pm2_ad5e-06"))
    assert _pm2(above)["status"] == "not_met"
    absent = evaluate_variant(missense_row(), Context(moi={"AD"}, refs=refs()), _book("pm2_ad5e-06"))
    assert met(absent, "PM2")[0]["strength"] == "moderate"


def test_c_imprinted_gene_doubles_the_dominant_limit():
    book = _book("pm2_ad5e-06+imprinted")
    ctx = Context(moi={"AD"}, refs=refs())
    lim = frequency_limits(ctx, book, "MAGEL2", "chr1-1000-C-T")
    assert lim["pm2"] == 1e-5 and lim["pm2_source"] == "imprinted" and "父源表現" in lim["pm2_from"]
    assert frequency_limits(ctx, book, "UBE3A", "x")["pm2_from"].startswith("（印記基因，母源表現")
    assert frequency_limits(ctx, book, "GENE1", "x")["pm2"] == 5e-6           # other genes keep B
    assert lim["bs1"] == book["frequency"]["bs1_ad_like"]                       # BS1 unchanged
    # 8e-6 is above the dominant limit (5e-6) but within the imprinted ×2 limit
    row = missense_row(GENE="MAGEL2", GNOMAD_E_AF="0.000008")
    r = evaluate_variant(row, ctx, book)
    e = met(r, "PM2")[0]
    assert e["strength"] == "supporting" and "印記基因" in e["reason"] and "1e-05" in e["reason"]
    plain = evaluate_variant(row, ctx, _book("pm2_ad5e-06"))
    assert _pm2(plain)["status"] == "not_met"
    # recessive-only imprinted gene: not touched
    rec = frequency_limits(Context(moi={"AR"}, refs=refs()), book, "MAGEL2", "x")
    assert rec["pm2_source"] == "default"


def test_c_fixed_imprinted_limit_and_ps4_follows_pm2():
    book = _book("imprinted_1e-05")
    row = missense_row(GENE="MAGEL2", GNOMAD_E_AF="0.000004222", CLINVAR_VARIATION_ID="190122")
    data = refs(clinvar_cases={"190122": {"submitters": 7, "individuals": 9}}, probands={})
    off = evaluate_variant(row, Context(moi={"AD"}, refs=data), _OFF)
    assert not met(off, "PM2") and not met(off, "PS4")
    on = evaluate_variant(row, Context(moi={"AD"}, refs=data), book)
    assert met(on, "PM2") and met(on, "PS4")[0]["strength"] == "supporting"
    both = V.merge_rulebook(book, V.RULE_VARIANTS["ps4_cv_1_5_10"])
    graded = evaluate_variant(row, Context(moi={"AD"}, refs=data), both)
    e = met(graded, "PS4")[0]
    assert e["strength"] == "moderate" and "依提交者數" in e["reason"]


def test_d_strength_by_submitter_count():
    cfg = _OFF["ps4"]
    assert clinvar_ps4_strength(0, cfg) is None and clinvar_ps4_strength(12, cfg) == "supporting"
    current = load_rulebook()["ps4"]
    assert [clinvar_ps4_strength(n, current) for n in (0, 1, 2, 3, 5, 6)] == \
        [None, "supporting", "supporting", "moderate", "moderate", "strong"]
    graded = dict(cfg, clinvar_strength_by_count=[[10, "strong"], [5, "moderate"], [1, "supporting"]])
    assert [clinvar_ps4_strength(n, graded) for n in (0, 1, 4, 5, 9, 10, 30)] == \
        [None, "supporting", "supporting", "moderate", "moderate", "strong", "strong"]
    for name, n, strength in (("ps4_cv_1_3_6", 3, "moderate"), ("ps4_cv_1_10_20", 20, "strong")):
        row = missense_row(CLINVAR_VARIATION_ID="5")
        data = refs(clinvar_cases={"5": {"submitters": n, "individuals": n}}, probands={})
        r = evaluate_variant(row, Context(moi={"AD"}, refs=data), _book(name))
        assert met(r, "PS4")[0]["strength"] == strength


def test_validation_variants_and_replay_detect_changes():
    for name in ("pm2_ad2e-06", "pm2_ad1e-05+imprinted", "imprinted_1e-05", "ps4_cv_1_5_10"):
        assert name in V.RULE_VARIANTS
    assert "PS4" in V.VARIANT_CRITERIA
    rb = _OFF
    data = refs(clinvar_cases={"5": {"submitters": 6, "individuals": 6}}, probands={})
    ctx = Context(moi={"AD"}, refs=data)
    rows = missense_row(CLINVAR_VARIATION_ID="5")
    result = evaluate_variant(rows, ctx, rb)
    row = rows[0] if isinstance(rows, list) else rows
    books = {"ps4": _book("ps4_cv_1_5_10"), "b": _book("pm2_ad5e-06")}
    impact = {n: V._Impact() for n in books}
    V._replay_frequency(impact, books, rb, rows, row, "chr1-1000-C-T", "GENE1", result, ctx, causative=False)
    assert impact["ps4"].changed == 1 and impact["ps4"].criteria["PS4 supporting→moderate"] == 1
    assert impact["b"].changed == 0          # absent from gnomAD: PM2 already met
