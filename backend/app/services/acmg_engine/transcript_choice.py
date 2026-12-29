"""Which transcript row represents a variant: shared by the SNV card and the
In-house ACMG rule so both describe the same gene and transcript.

A variant usually has one TSV row per overlapping transcript.  The card shows
one of them by default (the reviewer may switch); the rule evaluates one.
They used to differ: RNU4ATAC n.13C>T lies inside a CLASP1 intron, both rows
are MANE Select and MODIFIER, so the card showed RNU4ATAC (exon of the snRNA)
while the rule took CLASP1 (deep intronic → BP7, no OMIM disease → inheritance
unknown).  Order, best first:

1. the gene: a named gene (an unnamed lncRNA row is never chosen), then the
   gene with the most severe VEP consequence on any of its transcripts (an
   exon before an intron of another gene), then the gene whose best
   transcript type ranks higher, then the gene name;
2. within that gene: MANE Select > MANE Plus Clinical > canonical > APPRIS P1
   > other, then the most severe consequence, then a fixed text key.

Within a gene MANE wins even when another transcript has a more severe
consequence (ClinGen PVS1: the truncation must hit a biologically relevant
transcript).  :func:`more_severe_elsewhere` tells the card to flag it.

Standard library only; imported by ``adapters.snv_tsv`` and ``engine``.
"""
from __future__ import annotations

CONSEQUENCE_RANK = {
    "transcript_ablation": 1,
    "splice_acceptor_variant": 2,
    "splice_donor_variant": 3,
    "stop_gained": 4,
    "frameshift_variant": 5,
    "stop_lost": 6,
    "start_lost": 7,
    "transcript_amplification": 8,
    "inframe_insertion": 9,
    "inframe_deletion": 10,
    "missense_variant": 11,
    "protein_altering_variant": 12,
    "splice_region_variant": 13,
    "splice_donor_5th_base_variant": 14,
    "splice_donor_region_variant": 15,
    "splice_polypyrimidine_tract_variant": 16,
    "incomplete_terminal_codon_variant": 17,
    "stop_retained_variant": 18,
    "synonymous_variant": 19,
    "coding_sequence_variant": 20,
    "mature_miRNA_variant": 21,
    "5_prime_UTR_variant": 22,
    "3_prime_UTR_variant": 23,
    "non_coding_transcript_exon_variant": 24,
    "intron_variant": 25,
    "NMD_transcript_variant": 26,
    "non_coding_transcript_variant": 27,
    "upstream_gene_variant": 28,
    "downstream_gene_variant": 29,
    "intergenic_variant": 38,
}

TRANSCRIPT_TYPE_RANK = {
    "MANE_SELECT": 0,
    "MANE_PLUS_CLINICAL": 1,
    "CANONICAL": 2,
    "APPRIS_P1": 3,
    "BEST_CONSEQUENCE": 4,
}


def worst_consequence_rank(consequence) -> int:
    ranks = [CONSEQUENCE_RANK.get(part.strip(), 99)
             for part in str(consequence or "").split("&") if part.strip()]
    return min(ranks) if ranks else 99


def has_gene(gene) -> bool:
    text = str(gene or "").strip()
    return bool(text) and text not in {".", "-"}


def _gene_name(gene) -> str:
    return str(gene or "").strip() if has_gene(gene) else ""


def order(items, *, gene, consequence, transcript_type, key) -> list:
    """Sort transcript rows/options best first (see module docstring).

    ``gene``, ``consequence``, ``transcript_type`` and ``key`` read one field
    from an item."""
    items = list(items)
    best_csq: dict[str, int] = {}
    best_type: dict[str, int] = {}
    for item in items:
        name = _gene_name(gene(item))
        csq = worst_consequence_rank(consequence(item))
        ttype = TRANSCRIPT_TYPE_RANK.get(str(transcript_type(item) or "").strip().upper(), 9)
        best_csq[name] = min(best_csq.get(name, 99), csq)
        best_type[name] = min(best_type.get(name, 9), ttype)

    def rank(item):
        name = _gene_name(gene(item))
        return (
            0 if name else 1,
            best_csq[name],
            best_type[name],
            name,
            TRANSCRIPT_TYPE_RANK.get(str(transcript_type(item) or "").strip().upper(), 9),
            worst_consequence_rank(consequence(item)),
            str(key(item) or ""),
        )
    return sorted(items, key=rank)


def more_severe_elsewhere(chosen, items, *, gene, consequence) -> bool:
    """True when another transcript of the chosen row's gene has a more severe
    consequence than the chosen (MANE) row."""
    name = _gene_name(gene(chosen))
    if not name:
        return False
    mine = worst_consequence_rank(consequence(chosen))
    return any(_gene_name(gene(item)) == name and worst_consequence_rank(consequence(item)) < mine
               for item in items)


def _row_gene(row):
    return row.get("GENE")


def _row_csq(row):
    return row.get("CONSEQUENCE")


def _row_type(row):
    return row.get("TRANSCRIPT_TYPE")


def _row_key(row):
    # mirrors the card's option key, which starts with ``gene|transcript``
    return f"{str(row.get('GENE') or '').strip()}|{str(row.get('TRANSCRIPT') or '').strip()}"


def order_rows(rows) -> list:
    """:func:`order` for raw three-level TSV rows (GENE / CONSEQUENCE / TRANSCRIPT_TYPE)."""
    return order(rows, gene=_row_gene, consequence=_row_csq, transcript_type=_row_type, key=_row_key)


def _opt_gene(opt):
    return opt.get("gene_symbol")


def _opt_csq(opt):
    return opt.get("Consequence")


def _opt_type(opt):
    return opt.get("transcript_type")


def _opt_key(opt):
    return opt.get("key")


def order_options(options) -> list:
    """:func:`order` for the card's ``transcript_options``."""
    return order(options, gene=_opt_gene, consequence=_opt_csq, transcript_type=_opt_type, key=_opt_key)


def more_severe_options(chosen, options) -> list:
    """Options of the chosen option's gene with a more severe consequence."""
    name = _gene_name(_opt_gene(chosen))
    if not name:
        return []
    mine = worst_consequence_rank(_opt_csq(chosen))
    return [opt for opt in options
            if _gene_name(_opt_gene(opt)) == name and worst_consequence_rank(_opt_csq(opt)) < mine]
