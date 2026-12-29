"""PM6 (assumed de novo) from ClinVar submissions (case table schema 6, rulebook ``pm6``, off by default)."""
import io

from app.services.acmg_engine import Context, evaluate_variant
from app.services.acmg_engine import clinvar_cases as CC, parse as P, ref_store, validation
from app.services.acmg_engine.engine import load_rulebook

from test_acmg_engine import by_code, met, missense_row, refs


def _sub(scv, org, cls="Pathogenic", comment="", origin="germline", method="clinical testing", affected="yes",
         n=""):
    text = f"<Comment>{comment}</Comment>" if comment else ""
    number = f"<NumberOfIndividuals>{n}</NumberOfIndividuals>" if n else ""
    return f"""
   <ClinicalAssertion>
    <ClinVarAccession Accession="{scv}" OrgID="{org}"/>
    <Classification><GermlineClassification>{cls}</GermlineClassification>{text}</Classification>
    <ObservedInList><ObservedIn><Sample><Origin>{origin}</Origin><AffectedStatus>{affected}</AffectedStatus>{number}</Sample>
     <Method><MethodType>{method}</MethodType></Method></ObservedIn></ObservedInList>
   </ClinicalAssertion>"""


# Submissions of ClinVar 40493 (PTPN11 c.179G>C p.Gly60Ala), texts shortened
PTPN11 = [
    _sub("SCV000549986", "500031", comment=(
        "This missense change has been observed in individual(s) with Noonan syndrome (NS) (PMID: 11992261, "
        "16643459, 17020470). In at least one individual the variant was observed to be de novo. Invitae Evidence "
        "Modeling incorporating data from in vitro experimental studies (internal data) indicates that this missense "
        "variant is expected to disrupt PTPN11 function.")),
    _sub("SCV000061293", "21766", comment=(
        "The p.Gly60Ala variant has been reported in &gt;20 individuals with clinical features of Noonan syndrome "
        "(Tartaglia 2002, Roti 2006, LMM unpublished data). This variant occurred de novo in at least one of the "
        "affected individuals (Roti 2006). In summary, this variant meets our criteria based on its frequency in "
        "affected individuals, de novo occurrence, and absence from controls.")),
    _sub("SCV008019160", "1006", comment=(
        "This variant has been reported in multiple individuals with Noonan syndrome (Tartaglia et al. 2002. "
        "PubMed ID: 11992261; Roti et al. 2006. PubMed ID: 16643459) including a de novo occurrence (Roti et al. "
        "2006. PubMed ID: 16643459). Additionally, one patient had acute lymphoblastic leukemia.")),
    _sub("SCV005871477", "509999", comment=(
        "Missense variant in a gene that has a low rate of benign missense variation.;Assumed de novo, but without "
        "confirmation of paternity and maternity.;Novel missense change at an amino acid residue.")),
    _sub("SCV000992390", "505965", origin="de novo", method="case-control", n="2"),
    _sub("SCV000494452", "505000", origin="de novo"),
    _sub("SCV005074740", "504800", comment="PTPN11: PM1, PM2, PM5, PS4:Moderate, PP3, PS2:Supporting"),
    _sub("SCV005874276", "500188", comment="PS3, PM1, PM2, PM5, PM6_Strong, PP2"),
]
XML = ('<ClinVarVariationRelease>\n <VariationArchive VariationID="40493">\n  <ClassifiedRecord>'
       '<ClinicalAssertionList>' + "".join(PTPN11) + '</ClinicalAssertionList></ClassifiedRecord>\n'
       ' </VariationArchive>\n <VariationArchive VariationID="7">\n  <ClassifiedRecord><ClinicalAssertionList>'
       + _sub("SCV7", "1", comment="This variant was inherited from an unaffected parent and is therefore not de novo.")
       + _sub("SCV8", "2", comment="Parental testing was not performed, so it is unknown whether it occurred de novo.")
       + _sub("SCV9", "3", comment="De novo variants in this gene are a common cause of Noonan syndrome.")
       + _sub("SCV10", "4", comment="A different missense change at this codon occurred de novo in a patient.")
       + _sub("SCV11", "5", cls="Likely benign", comment="This variant occurred de novo in a patient.")
       + _sub("SCV12", "6", origin="de novo", affected="no")
       + '</ClinicalAssertionList></ClassifiedRecord>\n </VariationArchive>\n</ClinVarVariationRelease>')


def test_denovo_sentences_and_citations():
    got = CC.denovo_sentences("This variant occurred de novo in at least one of the affected individuals (Roti 2006).")
    assert got and got[0][1] == ["roti2006"]
    pg = CC.denovo_sentences("Reported in patients (Tartaglia et al. 2002. PubMed ID: 11992261) including a de novo "
                             "occurrence (Roti et al. 2006. PubMed ID: 16643459).")
    assert pg[0][1] == ["16643459", "roti2006"]                 # citations after the de novo phrase only
    assert CC.denovo_sentences("Assumed de novo, but without confirmation of paternity and maternity.")
    for text in ("This variant is not de novo.", "It is unknown whether this variant arose de novo in the patient.",
                 "Most cases of Noonan syndrome are caused by de novo pathogenic variants.",
                 "De novo mutations in PTPN11 cause Noonan syndrome.",
                 "Another variant at this codon occurred de novo in a patient."):
        assert CC.denovo_sentences(text) == [], text
    assert CC.citation_keys("Mutesa L, et al., 2008; Am. J. Hum. Genet., 2002") == ["mutesa2008"]


def test_parser_groups_ptpn11_submitters(tmp_path):
    records = {vid: dn for vid, _f, _b, _fn, _p, dn in CC.iter_records(io.BytesIO(XML.encode()))}
    denovo = records["40493"]
    # criteria codes alone (CeGaT PS2:Supporting, Greenwood PM6_Strong) are not de novo reports
    assert set(denovo) == {"500031", "21766", "1006", "509999", "505965", "505000"}
    assert denovo["505965"]["origin"] == 2 and not denovo["505965"]["text"]
    assert denovo["21766"]["keys"] == ["roti2006"] and set(denovo["1006"]["keys"]) == {"16643459", "roti2006"}
    assert CC.denovo_groups(denovo) == 5                        # LMM and PreventionGenetics cite Roti 2006
    assert not records.get("7")                                  # negations, generic, other variant, B/LB, unaffected
    xml = tmp_path / "v.xml"
    xml.write_text(XML, encoding="utf-8")
    out = tmp_path / CC.CASES_DB_NAME
    assert CC.build(xml, out, progress=lambda *_: None)["pm6_variants"] == 1
    r = ref_store.SqliteReferences(tmp_path / ref_store.REFS_DB_NAME, cases_db=out, ba1_exceptions=set())
    got = r.clinvar_denovo("40493")
    assert (got["submitters"], got["independent"]) == (6, 5) and got["detail"][0]["text"]
    assert r.clinvar_denovo("7") == {} and r.clinvar_denovo("") == {}
    explained = CC.explain_record(io.BytesIO(XML.encode()), "40493")
    assert [s["denovo"] is not None for s in explained["submissions"]] == [True] * 6 + [False] * 2


def _on(**cfg):
    rb = load_rulebook()
    return dict(rb, pm6=dict(rb["pm6"], enabled=True, **cfg))


def _dn(groups, submitters=None):
    return {"40493": {"submitters": submitters or groups, "independent": groups,
                      "detail": [{"scv": "SCV1", "snippet": "occurred de novo in a patient", "text": True}]}}


def test_pm6_on_in_rulebook():
    """v1.21 (user decision): on, both guards on, PS4 and PM6 may both be given."""
    rb = load_rulebook()
    assert rb["version"] >= "ngsui-acmg-v1.21"
    assert rb["pm6"]["enabled"] is True and rb["pm6"]["requires_pm2"] and rb["pm6"]["block_recurrent"]
    assert rb["pm6"]["exclusive_with_ps4"] is False
    variant = missense_row(CLINVAR_VARIATION_ID="40493")
    r = evaluate_variant(variant, Context(moi={"AD"}, refs=refs(denovo=_dn(5))))
    assert met(r, "PM6")[0]["strength"] == "strong"
    off = validation.merge_rulebook(rb, validation.RULE_VARIANTS["pm6_off"])
    assert not by_code(evaluate_variant(variant, Context(moi={"AD"}, refs=refs(denovo=_dn(5))), off), "PM6")


def test_pm6_points_and_strengths():
    variant = missense_row(CLINVAR_VARIATION_ID="40493")
    for groups, strength in ((1, "supporting"), (2, "moderate"), (3, "moderate"), (4, "strong"), (9, "strong")):
        r = evaluate_variant(variant, Context(moi={"AD"}, refs=refs(denovo=_dn(groups))), _on())
        e = met(r, "PM6")[0]
        assert e["strength"] == strength and f"{groups} 組" in e["reason"], groups
    merged = evaluate_variant(variant, Context(moi={"AD"}, refs=refs(denovo=_dn(5, submitters=6))), _on())
    assert "6 個提交者中引用相同文獻者合併，算 5 組" in met(merged, "PM6")[0]["reason"]
    assert "PM6_Strong" in merged["criteria_text"]
    for moi in ({"XLR"}, {"XL"}, {"AD", "AR"}):
        assert met(evaluate_variant(variant, Context(moi=moi, refs=refs(denovo=_dn(2))), _on()), "PM6")


def test_pm6_not_applicable_or_not_evaluated():
    variant = missense_row(CLINVAR_VARIATION_ID="40493")
    assert not by_code(evaluate_variant(variant, Context(moi={"AR"}, refs=refs(denovo=_dn(4))), _on()), "PM6")
    unknown = evaluate_variant(variant, Context(refs=refs(denovo=_dn(4))), _on())
    assert by_code(unknown, "PM6")[0]["status"] == "not_evaluated"
    old_table = evaluate_variant(variant, Context(moi={"AD"}, refs=refs()), _on())
    assert by_code(old_table, "PM6")[0]["status"] == "not_evaluated"
    none = evaluate_variant(variant, Context(moi={"AD"}, refs=refs(denovo={})), _on())
    assert by_code(none, "PM6")[0]["status"] == "not_met"
    common = evaluate_variant(missense_row(CLINVAR_VARIATION_ID="40493", GNOMAD_E_AF="0.02"),
                              Context(moi={"AD"}, refs=refs(denovo=_dn(4))), _on())
    assert by_code(common, "PM6")[0]["status"] == "not_met"


def test_pm6_follows_vcep_specification():
    variant = missense_row(CLINVAR_VARIATION_ID="40493", GENE="GENE1")

    def run(allowed, groups):
        spec = {"GENE1": {"criteria": {"PM6": allowed}, "label": "test VCEP"}}
        return evaluate_variant(variant, Context(moi={"AD"}, refs=refs(denovo=_dn(groups), vcep_specs=spec)),
                                dict(_on(), vcep={"enabled": True}))

    assert met(run(["supporting", "moderate"], 4), "PM6")[0]["strength"] == "moderate"     # capped
    assert by_code(run(["moderate"], 1), "PM6")[0]["status"] == "not_met"                   # below the floor
    assert met(run(["moderate"], 2), "PM6")[0]["strength"] == "moderate"
    assert by_code(run([], 4), "PM6")[0]["status"] == "not_met"                             # not used by the panel


def test_pm6_needs_pm2_and_no_inhouse_recurrence():
    # v10.139: not rare enough for PM2 (above the dominant 5e-6 limit, below BS1)
    rare_ish = missense_row(CLINVAR_VARIATION_ID="40493", GNOMAD_E_AF="0.0001")
    ctx = Context(moi={"AD"}, refs=refs(denovo=_dn(4)))
    guarded = by_code(evaluate_variant(rare_ish, ctx, _on()), "PM6")[0]
    assert guarded["status"] == "not_met" and "PM2" in guarded["reason"]
    assert met(evaluate_variant(rare_ish, ctx, _on(requires_pm2=False)), "PM6")
    # seen in many of our WES patients: ClinVar P/LP lifts the recurrence guard for PVS1 / PM2, not for PM6
    variant = missense_row(CLINVAR_VARIATION_ID="40493", CLINVAR_SIG="Pathogenic", CLINVAR_STARS="2")
    key = P.variant_key(variant)
    wes = Context(test_type="WES", moi={"AD"},
                  refs=refs(denovo=_dn(4), recurrence={key: 220}, recurrence_patients=250))
    result = evaluate_variant(variant, wes, _on())
    assert met(result, "PM2") and not result["flags"]
    blocked = by_code(result, "PM6")[0]
    assert blocked["status"] == "not_met" and "院內重複出現" in blocked["reason"]
    assert met(evaluate_variant(variant, wes, _on(block_recurrent=False)), "PM6")
    rare = Context(test_type="WES", moi={"AD"},
                   refs=refs(denovo=_dn(4), recurrence={key: 2}, recurrence_patients=250))
    assert met(evaluate_variant(variant, rare, _on()), "PM6")


def test_pm6_exclusive_with_ps4_keeps_the_stronger():
    variant = missense_row(CLINVAR_VARIATION_ID="40493")

    def run(groups, **cfg):
        ctx = Context(moi={"AD"}, refs=refs(denovo=_dn(groups), clinvar_cases={"40493": {"submitters": 6}},
                                            probands={}))
        return evaluate_variant(variant, ctx, _on(**cfg))

    both = run(1)
    assert met(both, "PS4")[0]["strength"] == "strong" and met(both, "PM6")[0]["strength"] == "supporting"
    weaker = run(1, exclusive_with_ps4=True)
    assert met(weaker, "PS4") and not met(weaker, "PM6")
    assert "只計較強者" in by_code(weaker, "PM6")[0]["reason"]
    tie = run(4, exclusive_with_ps4=True)                         # Strong and Strong: PS4 stays
    assert met(tie, "PS4") and not met(tie, "PM6")


def test_validation_variant():
    book = validation.merge_rulebook(load_rulebook(), validation.RULE_VARIANTS["pm6_on"])
    assert book["pm6"]["enabled"] is True and book["pm6"]["points_per_group"] == 0.5
    assert book["pm6"]["requires_pm2"] and book["pm6"]["block_recurrent"]
    loose = validation.merge_rulebook(load_rulebook(), validation.RULE_VARIANTS["pm6_on_loose"])
    assert not loose["pm6"]["requires_pm2"] and not loose["pm6"]["block_recurrent"]
    ps4x = validation.merge_rulebook(load_rulebook(), validation.RULE_VARIANTS["pm6_on_ps4x"])
    assert ps4x["pm6"]["exclusive_with_ps4"]
    assert "PM6" in validation.VARIANT_CRITERIA
