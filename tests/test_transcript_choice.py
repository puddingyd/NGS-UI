"""Card default transcript and In-house ACMG row come from one rule (v10.155)."""
from app.adapters import snv_tsv
from app.services.acmg_engine import Context, StaticReferences, evaluate_variant
from app.services.acmg_engine import transcript_choice as T
from app.services.acmg_engine.engine import _primary_row


def _row(gene, transcript, ttype, csq, hgvs_c, **extra):
    base = {
        "CHROM": "chr2", "POS": "121530892", "REF": "C", "ALT": "T",
        "GENE": gene, "TRANSCRIPT": transcript, "TRANSCRIPT_TYPE": ttype,
        "CONSEQUENCE": csq, "IMPACT": "MODIFIER", "HGVS_C": hgvs_c, "HGVS_P": ".",
        "ZYGOSITY": "het", "DP_DV": "60", "AD_DV": "30,30", "VAF_DV": "0.5",
        "PANGOLIN_SCORE": "0", "PHYLOP100": ".", "LOFTEE": ".", "LOFTEE_FILTER": ".",
    }
    base.update(extra)
    return base


CLASP1 = _row("CLASP1", "ENST00000696935", "MANE_SELECT", "intron_variant", "ENST00000696935.1:c.196-567G>A")
RNU4ATAC = _row("RNU4ATAC", "ENST00000580972", "MANE_SELECT", "non_coding_transcript_exon_variant",
                "ENST00000580972.2:n.13C>T")


def _card(rows):
    variants = {}
    for row in rows:
        snv_tsv.merge_snv_variant_row(variants, snv_tsv._row_to_variant(row))
    assert len(variants) == 1
    return next(iter(variants.values()))


def test_rnu4atac_exon_inside_clasp1_intron_card_and_rule_agree():
    # CLASP1 first in the TSV, both MANE Select and MODIFIER (25WE0094-nckuh)
    for rows in ([CLASP1, RNU4ATAC], [RNU4ATAC, CLASP1]):
        assert _primary_row(rows)["GENE"] == "RNU4ATAC"
        card = _card(rows)
        assert card["gene_symbol"] == "RNU4ATAC"
        assert not card.get("alt_transcript_more_severe")


def test_rule_on_rnu4atac_row_has_no_deep_intronic_bp7():
    result = evaluate_variant([CLASP1, RNU4ATAC], Context(refs=StaticReferences(), moi={"AR"}))
    assert result["gene"] == "RNU4ATAC"
    assert not [e for e in result["evidence"] if e["code"] == "BP7" and e["status"] == "met"]


def test_within_gene_mane_wins_and_card_flags_more_severe_alternative():
    mane = _row("GENE1", "ENST00000000001", "MANE_SELECT", "missense_variant", "ENST00000000001.1:c.100C>T",
                IMPACT="MODERATE")
    alt = _row("GENE1", "ENST00000009999", "BEST_CONSEQUENCE", "stop_gained", "ENST00000009999.1:c.300C>T",
               IMPACT="HIGH")
    for rows in ([alt, mane], [mane, alt]):
        assert _primary_row(rows)["TRANSCRIPT"] == "ENST00000000001"
        card = _card(rows)
        assert card["transcript_type"] == "MANE_SELECT"
        assert card["Consequence"] == "missense_variant"
        assert card["alt_transcript_more_severe"] is True
        assert len(card["alt_transcript_more_severe_keys"]) == 1
        assert [o["Consequence"] for o in card["transcript_options"]] == ["missense_variant", "stop_gained"]


def test_gene_with_most_severe_consequence_wins_even_without_mane():
    other = _row("GENEA", "ENST1", "MANE_SELECT", "intron_variant", "ENST1.1:c.10-500G>A")
    hit = _row("GENEB", "ENST2", "CANONICAL", "missense_variant", "ENST2.1:c.10G>A")
    assert _primary_row([other, hit])["GENE"] == "GENEB"
    assert _card([other, hit])["gene_symbol"] == "GENEB"


def test_unnamed_gene_row_is_never_chosen():
    lnc = _row(".", "ENST3", "MANE_SELECT", "non_coding_transcript_exon_variant", "ENST3.1:n.5C>T")
    th = _row("TH", "ENST4", "MANE_SELECT", "upstream_gene_variant", ".")
    assert _primary_row([lnc, th])["GENE"] == "TH"
    assert _card([lnc, th])["gene_symbol"] == "TH"


def test_more_severe_elsewhere_ignores_other_genes():
    rows = T.order_rows([CLASP1, RNU4ATAC])
    assert not T.more_severe_elsewhere(rows[0], rows, gene=lambda r: r["GENE"],
                                       consequence=lambda r: r["CONSEQUENCE"])
