"""ClinVar affected-case counts for PS4 B (proband counting, rulebook ``ps4``).

Reads the ClinVar VCV XML release (``ClinVarVCVRelease_00-latest.xml.gz``) and
keeps, per Variation ID, the submitters that reported the variant in an
affected individual:

* the submission (ClinicalAssertion) is current and not classified benign /
  likely benign by that submitter;
* an ObservedIn sample is germline (not somatic) with ``AffectedStatus`` yes;
* its method is one of ``methods`` (clinical testing, research, provider
  interpretation, case-control by default): literature-only and curation
  submissions repeat published cases and are left out.

PM3 (recessive disorders): in the same pass, submissions (any method, not
benign / likely benign, current) that describe the variant in a homozygous or
compound-heterozygous / in-trans / biallelic state in patients are collected,
from the structured ObservedData counts (``Homozygote``,
``CompoundHeterozygote``) and from the submitter's comment text (sentence
patterns; sentences about population databases, controls, unaffected people
or negations are skipped).  Up to three quoted snippets are kept so the
reviewer can check them.  A sentence that states the trans phase explicitly
("in trans" / "on the opposite allele"), not hedged ("presumed", "phase
unknown", "whether", "in cis"), with a partner named pathogenic or likely
pathogenic, marks the submitter as ``trans`` (schema 3; the partner condition
and ``pm3_independent`` from schema 4).  Submitters whose biallelic sentences
quote a common PMID describe the same published patients and are merged
(``pm3_independent`` groups, ``pm3_trans`` groups with an in-trans report).

PS3 (schema 3): submissions whose comment text reports a functional study
(experimental / in vitro / RNA / enzyme assays …) with an abnormal result for
this variant.  Sentences about in-silico predictions or modelling, other
variants (same codon, different substitution), negative / conflicting /
insufficient results or studies not performed are skipped; PMIDs quoted in
the sentence are kept.

PS4 (schema 5, rule v1.15): besides the affected submissions above,
``ps4_detail`` keeps, per submitter, P/LP submissions whose samples do not
state the affected status (``AffectedStatus`` unknown / not provided, a
counted method: ``kind`` "unknown") and P/LP submissions of any method
(literature only included) that cite publications (``kind`` "cited"), with
the PubMed IDs they cite (Citation elements outside the assertion-method
block, books such as GeneReviews skipped, and "PMID: …" in the comment).
The engine decides which of them count and drops general papers (the ACMG
guideline etc., rulebook ``ps4.general_pmids``).

PM6 (schema 6, rulebook ``pm6``, off until validated): per submitter, a de
novo occurrence of this variant from the structured sample origin
("de novo", a counted method, sample not marked unaffected) or from the
comment text (sentences naming de novo in patients; negations, hedges such as
"whether" / "unknown", generic statements about the gene and other variants
are skipped).  The PMIDs ("PMID" / "PubMed ID") and author-year citations
("Roti 2006", "Roti et al. 2006") quoted next to the de novo phrase are kept;
submitters quoting a common citation describe the same published patient and
form one group (``pm6_independent``).  Parentage confirmation cannot be read
reliably, so the engine scores every group as an assumed de novo.

Output ``clinvar_cases.sqlite`` (``cases``: variation_id, submitters,
individuals, submitter_ids, pm3_submitters, pm3_hom, pm3_comphet, pm3_detail,
pm3_trans, ps3_submitters, ps3_detail, pm3_independent, ps4_detail, pm6_submitters,
pm6_independent, pm6_detail; ``meta``).  The engine
caps PS4 from this table at Supporting, scores PM3 with the ClinGen SVI points
(explicit in trans 1, other biallelic reports 0.5 per group, at most Strong)
and caps PS3 at Supporting, because case details, independence and assay
validation cannot be checked.
"""
from __future__ import annotations

import gzip
import json
import os
import re
import shutil
import sqlite3
import subprocess
import time
import xml.etree.ElementTree as ET
from pathlib import Path

CASES_DB_NAME = "clinvar_cases.sqlite"
XML_NAME = "ClinVarVCVRelease_00-latest.xml.gz"
XML_URL = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/xml/" + XML_NAME
DEFAULT_METHODS = ("clinical testing", "research", "provider interpretation", "case-control")


def _local(tag) -> str:
    tag = tag if isinstance(tag, str) else ""
    return tag.rsplit("}", 1)[-1]


def _children(elem, name: str):
    return [c for c in elem if _local(c.tag) == name]


def _descendants(elem, name: str):
    return [c for c in elem.iter() if _local(c.tag) == name]


def _text(elem, name: str) -> str:
    for c in _descendants(elem, name):
        if c.text and c.text.strip():
            return c.text.strip()
    return ""


def _classification(assertion) -> str:
    """Submitter's germline classification (schema 2: Classification/GermlineClassification;
    schema 1: Interpretation/Description)."""
    for c in _children(assertion, "Classification"):
        value = _text(c, "GermlineClassification")
        if value:
            return value
    for c in _children(assertion, "Interpretation"):
        value = _text(c, "Description")
        if value:
            return value
    return ""


def _usable(assertion) -> bool:
    """Current submission that the submitter did not classify benign / likely benign."""
    status = ""
    for c in _children(assertion, "RecordStatus"):
        status = (c.text or "").strip().lower()
    if status and status != "current":
        return False
    cls = _classification(assertion).lower()
    return not ("benign" in cls and "pathogenic" not in cls)


# ── PM3: homozygous / compound heterozygous patients ──────────────────────
_BIALLELIC = re.compile(r"\b(homozyg\w*|compound[\s-]+heterozyg\w*|in[\s-]+trans\b|bi-?allelic|"
                        r"trans\s+configuration)", re.I)
_SKIP = re.compile(r"\b(gnomad|exac|1000\s*genomes|topmed|population|controls?|database|allele\s+frequency|"
                   r"unaffected|healthy|asymptomatic|carriers?\b|no\s+homozyg\w*|not\s+(?:been\s+)?"
                   r"(?:observed|reported|seen|found|detected|identified)|absent)", re.I)
_PERSON = re.compile(r"\b(affected|patients?|individuals?|probands?|cases?|famil(?:y|ies)|siblings?|"
                     r"child(?:ren)?|boys?|girls?|subjects?|infants?|members?|reported|identified|observed|"
                     r"detected|described)\b", re.I)
_SENTENCE = re.compile(r"(?<=[.;!?])\s+")
SNIPPET_CHARS = 240


def _texts(assertion) -> list[str]:
    out = []
    for c in assertion.iter():
        name = _local(c.tag)
        if name == "Comment" or (name == "Attribute" and (c.get("Type") or "") == "Description"):
            if c.text and c.text.strip():
                out.append(" ".join(c.text.split()))
    return out


def _snippet(sentence: str, start: int = 0, end: int = 0) -> str:
    """At most SNIPPET_CHARS of ``sentence``, centred on ``sentence[start:end]``."""
    sentence = sentence.strip()
    if len(sentence) <= SNIPPET_CHARS:
        return sentence
    middle = (start + end) // 2 if end > start else 0
    left = max(0, min(middle - SNIPPET_CHARS // 2, len(sentence) - (SNIPPET_CHARS - 2)))
    right = left + SNIPPET_CHARS - 2
    return ("…" if left else "") + sentence[left:right].strip() + ("…" if right < len(sentence) else "")


def biallelic_sentences(text: str) -> list[tuple[str, str]]:
    """[(kind, sentence)] with kind "hom" / "comphet" for sentences reporting patients in that state."""
    found = []
    for sentence in _SENTENCE.split(text or ""):
        hits = _BIALLELIC.findall(sentence)
        if not hits or _SKIP.search(sentence) or not _PERSON.search(sentence):
            continue
        kinds = {"hom" if h.lower().startswith("homozyg") else "comphet" for h in hits}
        for kind in sorted(kinds):
            found.append((kind, sentence.strip()))
    return found


# explicit trans phase (PM3 Strong, rule v1.13)
_TRANS = re.compile(r"\b(in[\s-]+trans\b|trans\s+configuration|"
                    r"(?:on\s+)?(?:the\s+)?(?:opposite|other|different|separate)\s+(?:parental\s+)?"
                    r"(?:allele|chromosome|haplotype)s?\b)", re.I)
_TRANS_HEDGE = re.compile(
    r"\b(?:presum\w*|possibl\w*|probabl\w*|likely|suspect\w*|assum\w*|thought|believed|inferred|predicted|"
    r"apparently)\s+(?:to\s+be\s+|as\s+)?(?:in[\s-]+trans|trans|on\s+(?:the\s+)?opposite)"
    r"|phase\s+(?:is\s+|was\s+|remains\s+)?(?:unknown|undetermined|unclear|not\s+(?:been\s+)?"
    r"(?:determined|known|established|confirmed|assessed))"
    r"|unknown\s+phase|phase[\s-]+unknown|undetermined\s+phase"
    r"|not\s+(?:been\s+)?(?:determined|confirmed|established|known|tested|available)\b"
    r"|\bwhether\b|\bif\s+(?:the|these|they)\b.{0,40}\bin[\s-]+trans|could\s+not|unable|\bin\s+cis\b"
    r"|parental\s+(?:testing|studies|samples|segregation)\s+(?:was\s+|were\s+)?(?:not|un)", re.I)
_UNCERTAIN_PARTNER = re.compile(r"uncertain\s+(?:clinical\s+)?significance|unknown\s+significance|"
                                r"\bVO?US\b|\bbenign\b|\bnot\s+(?:\w+\s+){0,2}pathogenic", re.I)
# the partner must be named pathogenic or likely pathogenic (rule v1.14)
_PLP_PARTNER = re.compile(r"(?<!non-)(?<!non )(?<!\w)pathogenic\b", re.I)


def explicit_trans(sentence: str, context: str = ""):
    """The match when ``sentence`` states the trans phase explicitly with a
    partner named pathogenic or likely pathogenic; None when hedged, in cis,
    with a VUS / benign partner or a partner whose class is not stated.
    ``context`` (the full stop-delimited sentence around a ``;`` clause) is also
    checked for hedges such as "parental testing was not performed; …"."""
    match = _TRANS.search(sentence or "")
    if not match:
        return None
    for text in (sentence, context):
        if text and (_TRANS_HEDGE.search(text) or _UNCERTAIN_PARTNER.search(text)):
            return None
    if not any(text and _PLP_PARTNER.search(text) for text in (sentence, context)):
        return None
    return match


def _full_sentence(text: str, clause: str) -> str:
    """The stop-delimited sentence of ``text`` that contains ``clause``."""
    at = text.find(clause)
    if at < 0:
        return clause
    start = max(text.rfind(c, 0, at) for c in ".!?") + 1
    stripped = clause.rstrip()
    if stripped.endswith((".", "!", "?")):              # the clause already ends the sentence
        return text[start:at + len(stripped)].strip()
    ends = [i for i in (text.find(c, at + len(clause)) for c in ".!?") if i >= 0]
    return text[start:(min(ends) + 1 if ends else len(text))].strip()


# ── PS3: functional studies (rule v1.13) ───────────────────────────────────
_FUNCTIONAL = re.compile(
    r"\b(functional(?:ly)?\s+(?:stud\w*|assay\w*|analys\w*|experiment\w*|characteri[sz]\w*|evidence|data|"
    r"evaluation|test\w*|expression)|experimental\s+(?:stud\w*|evidence|data)|in\s+vitro|in\s+vivo|"
    r"enzym\w*\s+(?:activit\w*|assay\w*)|minigene|rt-?pcr|(?:m?rna|cdna|transcript)\s+(?:stud\w*|analys\w*|"
    r"sequencing)|splicing\s+(?:assay\w*|stud\w*|analys\w*)|western\s+blot\w*|reporter\s+(?:gene\s+)?assay\w*|"
    r"electrophysiolog\w*|patch[\s-]clamp|(?:patient|cultured)[\s-]+(?:derived\s+)?(?:cells|fibroblasts|"
    r"lymphoblast\w*|lymphocytes|leukocytes)|cell[\s-]based|binding\s+assay\w*|knock-?in|"
    r"studies\s+(?:have\s+)?(?:shown|demonstrated)\s+that\s+this\s+(?:variant|alteration|(?:sequence\s+)?change)\s+"
    r"(?:results\s+in|causes|leads\s+to|disrupts|abolishes|activates|creates))\b", re.I)
_ABNORMAL = re.compile(
    r"\b(damaging|deleterious|deficien\w*|reduc\w*|decreas\w*|loss|lost|abolish\w*|abrogat\w*|impair\w*|"
    r"disrupt\w*|defect\w*|aberrant\w*|abnormal\w*|null|inactiv\w*|diminish\w*|lower|absent|undetectable|"
    r"dominant[\s-]negative|gain[\s-]of[\s-]function|affects?|affected|skip\w*|retention|cryptic|truncat\w*|"
    r"mislocali[sz]\w*|unstable|instability|degrad\w*|misfold\w*|altered|alters|residual|haploinsufficien\w*)\b",
    re.I)
_FUNCTIONAL_SKIP = re.compile(
    r"in\s+silico|predict\w*|computational|algorithm\w*|model(?:l)?ing|expected\s+to|\bsift\b|polyphen|"
    r"\brevel\b|\bcadd\b|spliceai|maxent|conservation|"
    r"different\s+(?:amino|variant|substitution|nucleotide|missense|change|alteration)|"
    r"another\s+(?:variant|missense|alteration|substitution|change|mutation)|other\s+(?:variants|missense|mutations)|"
    r"same\s+(?:codon|residue|position|amino)|this\s+(?:codon|residue|amino\s+acid\s+position)|nearby|neighbo|"
    r"adjacent|similar\s+(?:variant|change|alteration)|knock-?out|"
    r"no\s+(?:significant\s+|appreciable\s+|detectable\s+|substantial\s+|obvious\s+|apparent\s+|measurable\s+)?"
    r"(?:damaging\s+)?(?:effect|impact|difference|change|alteration|reduction|loss|defect)|"
    r"\b(?:does|did|do|was|were|is|has|have)\s+not\b|\bnot\s+(?:substantially\s+|significantly\s+)?"
    r"(?:affect|alter|disrupt|impair|reduce|impact|change)|\bnormal\b|comparable|similar\s+to\s+(?:the\s+)?wild|"
    r"wild[\s-]?type[\s-]like|indistinguishable|retain\w*|conflicting|insufficient|inconclusive|unclear|"
    r"uncertain|no\s+functional|absence\s+of\s+functional|not\s+(?:been\s+)?functionally|"
    r"have\s+not\s+been|has\s+not\s+been|were\s+not\s+performed|unknown", re.I)
_PMID = re.compile(r"\bPMIDs?[:\s]*((?:\d{5,9}[,;\s]*(?:and\s+)?)+)", re.I)


def pmids_in(text: str) -> list[str]:
    """PMIDs quoted as "PMID: 123, 456" in ``text``, in order, without repeats."""
    out: list[str] = []
    for group in _PMID.findall(text or ""):
        out += [p for p in re.findall(r"\d{5,9}", group) if p not in out]
    return out


def functional_sentences(text: str) -> list[tuple[str, re.Match, list[str]]]:
    """[(sentence, functional-term match, PMIDs)] reporting an abnormal functional result for this variant."""
    found = []
    for sentence in _SENTENCE.split(text or ""):
        match = _FUNCTIONAL.search(sentence)
        if not match or not _ABNORMAL.search(sentence) or _FUNCTIONAL_SKIP.search(sentence):
            continue
        found.append((sentence.strip(), match, pmids_in(sentence)))
    return found


def _assertion_functional(assertion) -> dict | None:
    """{"snippet", "pmids"} when the submission's text reports an abnormal functional study."""
    snippet, pmids = "", []
    for text in _texts(assertion):
        for sentence, match, found in functional_sentences(text):
            if not snippet:
                snippet = _snippet(sentence, match.start(), match.end())
            pmids += [p for p in found if p not in pmids]
    return {"snippet": snippet, "pmids": pmids[:10]} if snippet else None


def _structured_biallelic(assertion) -> dict[str, int]:
    """ObservedData counts such as ``Attribute Type="CompoundHeterozygote" integerValue="2"``."""
    out = {"hom": 0, "comphet": 0}
    for observed in _descendants(assertion, "ObservedIn"):
        samples = _children(observed, "Sample")
        if samples and _text(samples[0], "AffectedStatus").lower() == "no":
            continue
        for attr in _descendants(observed, "Attribute"):
            kind = (attr.get("Type") or "").lower().replace("_", "").replace(" ", "")
            raw = attr.get("integerValue") or (attr.text or "").strip()
            value = int(raw) if raw.isdigit() else 0
            if not value:
                continue
            if kind.startswith("compoundheterozygote"):
                out["comphet"] += value
            elif kind.startswith("homozygote"):
                out["hom"] += value
    return out


def _assertion_biallelic(assertion) -> dict | None:
    """{"hom", "comphet", "trans", "snippet", "pmids"} when the submission reports biallelic
    patients; the snippet quotes the explicit in-trans sentence when there is one and
    ``pmids`` are the PMIDs quoted in the biallelic sentences (used to merge submitters
    that describe the same published patients)."""
    counts = _structured_biallelic(assertion)
    snippet, trans_snippet, text_kinds, pmids = "", "", set(), []
    for text in _texts(assertion):
        for kind, sentence in biallelic_sentences(text):
            text_kinds.add(kind)
            context = _full_sentence(text, sentence)
            pmids += [p for p in pmids_in(context) if p not in pmids]
            trans = explicit_trans(sentence, context) if kind == "comphet" else None
            if trans and not trans_snippet:
                trans_snippet = _snippet(sentence, trans.start(), trans.end())
            if not snippet:
                hit = _BIALLELIC.search(sentence)
                snippet = _snippet(sentence, hit.start(), hit.end()) if hit else _snippet(sentence)
    hom = counts["hom"] or ("hom" in text_kinds)
    comphet = counts["comphet"] or ("comphet" in text_kinds)
    if not (hom or comphet):
        return None
    if not snippet:
        parts = [f"{counts['hom']} homozygote(s)" if counts["hom"] else "",
                 f"{counts['comphet']} compound heterozygote(s)" if counts["comphet"] else ""]
        snippet = "ClinVar observation counts: " + ", ".join(p for p in parts if p)
    return {"hom": int(bool(hom)), "comphet": int(bool(comphet)), "trans": int(bool(trans_snippet)),
            "snippet": trans_snippet or snippet, "pmids": pmids[:20]}


def _union_groups(entries: dict, keys_of) -> dict[str, list[str]]:
    """{root: [submitters]}: submitters sharing any key (``keys_of(info)``) join one group."""
    parent = {who: who for who in entries}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    by_key: dict[str, str] = {}
    for who, info in sorted(entries.items()):
        for key in keys_of(info) or ():
            if key in by_key:
                parent[find(who)] = find(by_key[key])
            else:
                by_key[key] = who
    groups: dict[str, list[str]] = {}
    for who in sorted(entries):
        groups.setdefault(find(who), []).append(who)
    return groups


def independent_groups(biallelic: dict) -> tuple[int, int]:
    """(groups, groups with an explicit in-trans report): submitters whose biallelic
    sentences quote a common PMID describe the same published patients and count once;
    submitters without a PMID count on their own."""
    groups = _union_groups(biallelic, lambda info: info.get("pmids"))
    trans = sum(max(int(biallelic[w].get("trans") or 0) for w in members) for members in groups.values())
    return len(groups), trans


# ── PM6: de novo occurrences (schema 6) ────────────────────────────────────
_DE_NOVO = re.compile(r"\bde[\s-]*novo\b", re.I)
_DN_SKIP = re.compile(
    r"\bnot\s+(?:\w+\s+){0,3}de[\s-]*novo|\bnon[\s-]*de[\s-]*novo|\bno\s+(?:\w+\s+)?de[\s-]*novo|"
    r"\bwhether\b|\bunknown\b|\bundetermined\b|\bunclear\b|could\s+not|\bunable\b|"
    r"not\s+(?:been\s+)?(?:determined|known|established|tested|available|performed|assessed|confirmed\s+to\s+be)\b|"
    r"\bif\s+(?:the|this|it)\b.{0,40}de[\s-]*novo|"
    r"de[\s-]*novo\s+(?:\w+\s+){0,2}(?:variants|mutations|alterations|changes|events|cases)\b|"
    r"\b(?:most|majority|typically|usually|often|frequently|commonly|generally)\b[^.;]{0,60}de[\s-]*novo|"
    r"\b(?:can|may|could)\s+(?:\w+\s+){0,2}(?:occur|arise|be)\b[^.;]{0,30}de[\s-]*novo|"
    r"different\s+(?:amino|variant|substitution|nucleotide|missense|change|alteration)|"
    r"another\s+(?:variant|missense|alteration|substitution|change|mutation)|"
    r"same\s+(?:codon|residue|position|amino)", re.I)
_DN_PERSON = re.compile(r"\b(patients?|individuals?|probands?|affected|child(?:ren)?|cases?|famil(?:y|ies)|"
                        r"boys?|girls?|infants?|fetus(?:es)?|subjects?|sibs?|occurr\w*|arose|arisen|"
                        r"observed|identified|detected|reported|found|confirmed|shown|assumed|presumed)\b", re.I)
_PUBMED_ID = re.compile(r"\bPub\s*Med\s*(?:ID)?\s*[:#]?\s*(\d{5,9})", re.I)
_AUTHOR_YEAR = re.compile(r"\b([A-Z][a-z][A-Za-z'\-]+)(?:\s+[A-Z]{1,3}\b\.?)?,?(?:\s+et\.?\s*al\.?)?"
                          r"[,._\s]+((?:19|20)\d{2})\b")
_NOT_AUTHOR = {"genet", "gene", "genes", "genetics", "med", "medicine", "hum", "pediatr", "clin", "nat", "biol",
               "res", "mol", "am", "eur", "the", "this", "and", "with", "clinvar", "gnomad", "exac", "hgmd",
               "january", "february", "march", "april", "may", "june", "july", "august", "september",
               "october", "november", "december", "jan", "feb", "mar", "apr", "jun", "jul", "aug", "sep",
               "sept", "oct", "nov", "dec", "since", "until", "from", "before", "after", "version", "release"}


_NO_STOP_WORDS = {"al", "e.g", "i.e", "vs", "fig", "no", "ref", "refs", "approx", "ca"}


def _is_stop(text: str, i: int) -> bool:
    """``text[i]`` ends a sentence; not the full stop of "et al.", "e.g." or an initial ("M.").
    A semicolon always ends one (lists such as "…variation.;Assumed de novo…")."""
    if text[i] == ";":
        return True
    if text[i] not in ".!?" or (i + 1 < len(text) and not text[i + 1].isspace()):
        return False
    if text[i] == ".":
        word = text[:i].rsplit(None, 1)[-1] if text[:i].strip() else ""
        word = word.lstrip("(")
        if word.lower() in _NO_STOP_WORDS or (len(word) == 1 and word.isupper()):
            return False
    return True


def _dn_window(text: str, start: int, end: int) -> tuple[int, int]:
    """Sentence around ``text[start:end]``; full stops inside parentheses (citations) do not end it."""
    left, depth = 0, 0
    for i in range(start - 1, -1, -1):
        c = text[i]
        if c == ")":
            depth += 1
        elif c == "(":
            depth = max(0, depth - 1)
        elif depth == 0 and _is_stop(text, i):
            left = i + 1
            break
    right, depth = len(text), 0
    for i in range(end, len(text)):
        c = text[i]
        if c == "(":
            depth += 1
        elif c == ")":
            depth = max(0, depth - 1)
        elif depth == 0 and _is_stop(text, i):
            right = i + 1
            break
    return left, right


def citation_keys(text: str) -> list[str]:
    """PMIDs ("PMID: 1", "PubMed ID: 1") and author-year keys ("roti2006") quoted in ``text``."""
    out: list[str] = []
    for p in pmids_in(text) + _PUBMED_ID.findall(text or ""):
        if p not in out:
            out.append(p)
    for name, year in _AUTHOR_YEAR.findall(text or ""):
        key = f"{name.lower()}{year}"
        if name.lower() not in _NOT_AUTHOR and key not in out:
            out.append(key)
    return out


def denovo_sentences(text: str) -> list[tuple[str, list[str]]]:
    """[(snippet, citation keys)] for sentences reporting this variant de novo in a patient.

    The keys come from the part after the de novo phrase (the citation usually
    follows it); when that part quotes none, from the whole sentence."""
    found, seen = [], set()
    text = text or ""
    for match in _DE_NOVO.finditer(text):
        left, right = _dn_window(text, match.start(), match.end())
        if (left, right) in seen:
            continue
        seen.add((left, right))
        sentence = text[left:right]
        if _DN_SKIP.search(sentence) or not _DN_PERSON.search(sentence):
            continue
        keys = citation_keys(text[match.end():right]) or citation_keys(sentence)
        found.append((_snippet(sentence, match.start() - left, match.end() - left), keys))
    return found


def _structured_denovo(assertion, methods: set) -> int:
    """Individuals reported with a de novo sample origin (counted method, not unaffected); 0 when none."""
    best = 0
    for observed in _descendants(assertion, "ObservedIn"):
        samples = _children(observed, "Sample")
        sample = samples[0] if samples else None
        if sample is None or "de novo" not in " ".join(_text(sample, "Origin").lower().replace("-", " ").split()):
            continue
        if _text(sample, "AffectedStatus").lower() in ("no", "not applicable"):
            continue
        found = {(_text(m, "MethodType") or "").lower() for m in _descendants(observed, "Method")}
        if found and not found & methods:
            continue
        number = _text(sample, "NumberOfIndividuals")
        best = max(best, int(number) if number.isdigit() and int(number) > 0 else 1)
    return best


def _assertion_denovo(assertion, methods: set) -> dict | None:
    """{"origin", "text", "snippet", "keys"} when the submission reports this variant de novo."""
    origin = _structured_denovo(assertion, methods)
    snippet, keys = "", []
    for text in _texts(assertion):
        for found, cited in denovo_sentences(text):
            snippet = snippet or found
            keys += [k for k in cited if k not in keys]
    if not (origin or snippet):
        return None
    return {"origin": origin, "text": int(bool(snippet)),
            "snippet": snippet or f"ClinVar 樣本來源為 de novo（{origin} 位）", "keys": keys[:20]}


def _merge_denovo(old: dict | None, new: dict) -> dict:
    if old is None:
        return dict(new)
    out = dict(old)
    out["origin"] = max(old["origin"], new["origin"])
    if new["text"] and not old["text"]:
        out["text"], out["snippet"], out["scv"] = 1, new["snippet"], new.get("scv", old.get("scv"))
    out["keys"] = old["keys"] + [k for k in new["keys"] if k not in old["keys"]]
    return out


def denovo_groups(denovo: dict) -> int:
    """Independent de novo groups: submitters quoting a common citation count once."""
    return len(_union_groups(denovo, lambda info: info.get("keys")))


def _assertion_cases(assertion, methods: set) -> int | None:
    """Affected individuals (≥1) reported by one submission, or None if it does not qualify."""
    best = None
    for observed in _descendants(assertion, "ObservedIn"):
        samples = _children(observed, "Sample")
        sample = samples[0] if samples else None
        if sample is None:
            continue
        if _text(sample, "AffectedStatus").lower() != "yes":
            continue
        origin = _text(sample, "Origin").lower()
        if "somatic" in origin:
            continue
        found = {(_text(m, "MethodType") or "").lower() for m in _descendants(observed, "Method")}
        if not found & methods:
            continue
        number = _text(sample, "NumberOfIndividuals")
        count = int(number) if number.isdigit() and int(number) > 0 else 1
        best = max(best or 0, count)
    return best


_UNSTATED = {"", "unknown", "not provided"}
PS4_KIND_ORDER = {"affected": 0, "unknown": 1, "cited": 2}


def is_plp(classification: str) -> bool:
    """Submitter classification pathogenic / likely pathogenic (low penetrance included)."""
    cls = (classification or "").lower()
    return "pathogenic" in cls and not any(w in cls for w in ("benign", "uncertain", "conflicting"))


def citations(assertion) -> list[str]:
    """PubMed IDs a submission cites, in order without repeats.

    Citation elements anywhere in the assertion except the assertion-method
    block (the lab's scoring guideline) and book citations (GeneReviews has a
    BookShelf ID), then "PMID: …" quoted in the comment text."""
    out: list[str] = []

    def walk(elem):
        for child in elem:
            name = _local(child.tag)
            if name == "AttributeSet" and any((a.get("Type") or "") == "AssertionMethod"
                                              for a in _children(child, "Attribute")):
                continue
            if name == "Citation":
                ids = {(i.get("Source") or ""): (i.text or "").strip() for i in _children(child, "ID")}
                pmid = ids.get("PubMed", "")
                if pmid.isdigit() and "BookShelf" not in ids and pmid not in out:
                    out.append(pmid)
                continue
            walk(child)

    walk(assertion)
    for text in _texts(assertion):
        out += [p for p in pmids_in(text) if p not in out]
    return out


def _assertion_ps4(assertion, methods: set) -> dict | None:
    """{"kind", "n", "pmids"} for PS4 or None.

    ``affected``: an affected germline sample with a counted method (any
    non-B/LB classification, ``n`` individuals); otherwise for P/LP only:
    ``unknown`` when a germline sample with a counted method does not state
    the affected status, ``cited`` when the submission (any method, a sample
    not marked unaffected) cites publications."""
    cases = _assertion_cases(assertion, methods)
    pmids = citations(assertion)
    if cases:
        return {"kind": "affected", "n": cases, "pmids": pmids}
    if not is_plp(_classification(assertion)):
        return None
    unknown = cited = False
    for observed in _descendants(assertion, "ObservedIn"):
        samples = _children(observed, "Sample")
        sample = samples[0] if samples else None
        if sample is None or "somatic" in _text(sample, "Origin").lower():
            continue
        status = _text(sample, "AffectedStatus").lower()
        if status in ("no", "not applicable"):
            continue
        found = {(_text(m, "MethodType") or "").lower() for m in _descendants(observed, "Method")}
        if status in _UNSTATED and found & methods:
            unknown = True
        cited = True
    if unknown:
        return {"kind": "unknown", "n": 0, "pmids": pmids}
    if cited and pmids:
        return {"kind": "cited", "n": 0, "pmids": pmids}
    return None


def _merge_ps4(old: dict | None, new: dict) -> dict:
    """One entry per submitter: the strongest kind, PMIDs of all its submissions."""
    if old is None:
        return dict(new)
    best = dict(old if PS4_KIND_ORDER[old["kind"]] <= PS4_KIND_ORDER[new["kind"]] else new)
    best["n"] = max(old["n"], new["n"])
    best["pmids"] = old["pmids"] + [p for p in new["pmids"] if p not in old["pmids"]]
    return best


def iter_records(stream, methods=DEFAULT_METHODS):
    """Yield (variation_id, {submitter: affected individuals}, {submitter: biallelic evidence},
    {submitter: functional-study evidence}, {submitter: PS4 evidence}, {submitter: de novo evidence})."""
    methods = {m.lower() for m in methods}
    variation = ""
    found: dict[str, int] = {}
    biallelic: dict[str, dict] = {}
    functional: dict[str, dict] = {}
    ps4: dict[str, dict] = {}
    denovo: dict[str, dict] = {}
    root = None
    for event, elem in ET.iterparse(stream, events=("start", "end")):
        name = _local(elem.tag)
        if event == "start":
            if root is None:
                root = elem
            if name == "VariationArchive":
                variation = elem.get("VariationID") or ""
                found, biallelic, functional, ps4, denovo = {}, {}, {}, {}, {}
            continue
        if name == "ClinicalAssertion":
            if _usable(elem):
                acc = _children(elem, "ClinVarAccession")
                who = (acc[0].get("OrgID") or acc[0].get("SubmitterName") or acc[0].get("Accession")) if acc else ""
                who = who or f"scv{len(found) + len(biallelic) + len(functional)}"
                scv = acc[0].get("Accession", "") if acc else ""
                entry = _assertion_ps4(elem, methods)
                if entry:
                    if entry["kind"] == "affected":
                        found[who] = max(found.get(who, 0), entry["n"])
                    ps4[who] = _merge_ps4(ps4.get(who), dict(entry, scv=scv))
                pm3 = _assertion_biallelic(elem)
                if pm3:
                    pm3["scv"] = scv
                    old = biallelic.get(who)
                    if old is not None:      # several submissions by one submitter: one entry
                        pmids = old["pmids"] + [p for p in pm3["pmids"] if p not in old["pmids"]]
                        if pm3["trans"] <= old["trans"]:
                            pm3 = old
                        pm3["pmids"] = pmids
                    biallelic[who] = pm3
                ps3 = _assertion_functional(elem)
                if ps3 and who not in functional:
                    ps3["scv"] = scv
                    functional[who] = ps3
                pm6 = _assertion_denovo(elem, methods)
                if pm6:
                    denovo[who] = _merge_denovo(denovo.get(who), dict(pm6, scv=scv))
            elem.clear()
        elif name == "VariationArchive":
            if variation and (found or biallelic or functional or ps4 or denovo):
                yield variation, found, biallelic, functional, ps4, denovo
            elem.clear()
            if root is not None:
                root.clear()


def explain_record(stream, variation_id, methods=DEFAULT_METHODS) -> dict | None:
    """Why each submission of one VariationArchive did or did not count for PS4.

    Read-only diagnostic: stops at the end of the matching record; None when
    the Variation ID is not in the file."""
    methods = {m.lower() for m in methods}
    target = str(variation_id)
    inside, root = False, None
    record = None
    for event, elem in ET.iterparse(stream, events=("start", "end")):
        name = _local(elem.tag)
        if event == "start":
            if root is None:
                root = elem
            if name == "VariationArchive":
                inside = (elem.get("VariationID") or "") == target
                if inside:
                    record = {"variation_id": target, "accession": elem.get("Accession", ""),
                              "name": elem.get("VariationName", ""), "submissions": []}
            continue
        if name == "ClinicalAssertion" and inside:
            acc = _children(elem, "ClinVarAccession")
            status = ""
            for c in _children(elem, "RecordStatus"):
                status = (c.text or "").strip()
            samples = []
            for observed in _descendants(elem, "ObservedIn"):
                found = _children(observed, "Sample")
                sample = found[0] if found else None
                samples.append({
                    "affected": _text(sample, "AffectedStatus") if sample is not None else "",
                    "origin": _text(sample, "Origin") if sample is not None else "",
                    "individuals": _text(sample, "NumberOfIndividuals") if sample is not None else "",
                    "methods": sorted({(_text(m, "MethodType") or "") for m in _descendants(observed, "Method")}),
                })
            record["submissions"].append({
                "scv": acc[0].get("Accession", "") if acc else "",
                "submitter": (acc[0].get("SubmitterName") or acc[0].get("OrgID") or "") if acc else "",
                "status": status, "classification": _classification(elem),
                "usable": _usable(elem), "counted_individuals": _assertion_cases(elem, methods),
                "ps4": _assertion_ps4(elem, methods) if _usable(elem) else None,
                "denovo": _assertion_denovo(elem, methods) if _usable(elem) else None,
                "pmids": citations(elem), "observed_in": samples,
            })
        if name == "VariationArchive":
            if inside:
                return record
            elem.clear()
            if root is not None:
                root.clear()
        elif name == "ClinicalAssertion" and not inside:
            elem.clear()
    return None


def extract_record(path: Path, variation_id) -> bytes | None:
    """Raw XML of one VariationArchive, cut out with an external awk (much faster than
    parsing the whole file in Python); None when not found, raises when the tools are missing."""
    vid = str(variation_id)
    if not vid.isdigit():
        raise ValueError("Variation ID must be digits")
    awk = shutil.which("awk")
    if not awk:
        raise FileNotFoundError("awk")
    program = ('index($0, "<VariationArchive ") && index($0, "VariationID=\\"' + vid + '\\"") { p = 1 } '
               'p { print } p && index($0, "</VariationArchive>") { exit }')
    stream, proc = open_xml(path)
    try:
        cut = subprocess.run([awk, program], stdin=stream, stdout=subprocess.PIPE,
                             env={**os.environ, "LC_ALL": "C"}, check=False)
    finally:
        if proc is not None:
            proc.kill()
            proc.wait()
    block = cut.stdout
    return block if b"<VariationArchive" in block else None


def iter_cases(stream, methods=DEFAULT_METHODS):
    """Yield (variation_id, {submitter: individuals}) per VariationArchive with affected cases."""
    for variation, found, *_ in iter_records(stream, methods):
        if found:
            yield variation, found


def open_xml(path: Path):
    """Decompressed stream; uses an external gzip when available (faster)."""
    path = Path(path)
    if str(path).endswith(".gz"):
        gz = shutil.which("pigz") or shutil.which("gzip")
        if gz:
            proc = subprocess.Popen([gz, "-dc", str(path)], stdout=subprocess.PIPE)
            return proc.stdout, proc
        return gzip.open(path, "rb"), None
    return open(path, "rb"), None


def build(xml_path: Path, out: Path, *, release: str = "", methods=DEFAULT_METHODS, progress=print) -> dict:
    """Parse ``xml_path`` and atomically write ``out``; returns stats."""
    started = time.time()
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_name(f".{out.name}.{os.getpid()}.tmp")
    tmp.unlink(missing_ok=True)
    conn = sqlite3.connect(tmp)
    stream, proc = open_xml(xml_path)
    variants = 0
    try:
        conn.executescript("""
            PRAGMA journal_mode=OFF; PRAGMA synchronous=OFF;
            CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT NOT NULL);
            CREATE TABLE cases (variation_id TEXT PRIMARY KEY, submitters INTEGER NOT NULL,
                                individuals INTEGER NOT NULL, submitter_ids TEXT NOT NULL,
                                pm3_submitters INTEGER NOT NULL DEFAULT 0, pm3_hom INTEGER NOT NULL DEFAULT 0,
                                pm3_comphet INTEGER NOT NULL DEFAULT 0, pm3_detail TEXT NOT NULL DEFAULT '[]',
                                pm3_trans INTEGER NOT NULL DEFAULT 0, ps3_submitters INTEGER NOT NULL DEFAULT 0,
                                ps3_detail TEXT NOT NULL DEFAULT '[]', pm3_independent INTEGER NOT NULL DEFAULT 0,
                                ps4_detail TEXT NOT NULL DEFAULT '[]',
                                pm6_submitters INTEGER NOT NULL DEFAULT 0, pm6_independent INTEGER NOT NULL DEFAULT 0,
                                pm6_detail TEXT NOT NULL DEFAULT '[]')
                                WITHOUT ROWID;
        """)
        batch = []
        pm3_variants = ps3_variants = ps4_variants = pm6_variants = 0
        sql = "INSERT OR REPLACE INTO cases VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)"
        for variation, found, biallelic, functional, ps4, denovo in iter_records(stream, methods):
            ordered = sorted(biallelic.items(), key=lambda kv: (-kv[1]["trans"], kv[0]))
            detail = [{"scv": b["scv"], "snippet": b["snippet"], "trans": bool(b["trans"]),
                       "pmids": b["pmids"][:5]} for _, b in ordered][:3]
            groups, trans_groups = independent_groups(biallelic)
            ps3_detail = [{"scv": f["scv"], "snippet": f["snippet"], "pmids": f["pmids"]}
                          for _, f in sorted(functional.items())][:3]
            batch.append((variation, len(found), sum(found.values()), ",".join(sorted(found)),
                          len(biallelic), sum(b["hom"] for b in biallelic.values()),
                          sum(b["comphet"] for b in biallelic.values()),
                          json.dumps(detail, ensure_ascii=False), trans_groups,
                          len(functional), json.dumps(ps3_detail, ensure_ascii=False), groups,
                          json.dumps([{"kind": e["kind"], "n": e["n"], "scv": e["scv"], "pmids": e["pmids"][:10]}
                                      for _, e in sorted(ps4.items(), key=lambda kv: (
                                          PS4_KIND_ORDER[kv[1]["kind"]], kv[0]))], ensure_ascii=False),
                          len(denovo), denovo_groups(denovo) if denovo else 0,
                          json.dumps([{"scv": d.get("scv", ""), "snippet": d["snippet"], "origin": d["origin"],
                                       "text": bool(d["text"]), "keys": d["keys"][:5]}
                                      for _, d in sorted(denovo.items(), key=lambda kv: (-kv[1]["text"], kv[0]))][:5],
                                     ensure_ascii=False)))
            variants += 1
            pm6_variants += bool(denovo)
            ps4_variants += bool(ps4)
            pm3_variants += bool(biallelic)
            ps3_variants += bool(functional)
            if len(batch) >= 5000:
                conn.executemany(sql, batch)
                batch.clear()
                progress(f"  ClinVar 個案資料：{variants:,} 個變異")
        conn.executemany(sql, batch)
        meta = {"schema_version": "6", "release": release, "source": str(xml_path),
                "methods": ",".join(methods), "variants": str(variants), "pm3_variants": str(pm3_variants),
                "ps3_variants": str(ps3_variants), "ps4_variants": str(ps4_variants),
                "pm6_variants": str(pm6_variants),
                "built_at": time.strftime("%Y-%m-%dT%H:%M:%S")}
        conn.executemany("INSERT INTO meta VALUES (?,?)", sorted(meta.items()))
        conn.commit()
    except BaseException:
        conn.close()
        tmp.unlink(missing_ok=True)
        raise
    finally:
        if proc is not None:
            stream.close()
            proc.wait()
    conn.close()
    if proc is not None and proc.returncode not in (0, None):
        tmp.unlink(missing_ok=True)
        raise RuntimeError(f"解壓縮 {xml_path} 失敗（exit {proc.returncode}）")
    os.replace(tmp, out)
    return {"variants": variants, "pm3_variants": pm3_variants, "ps3_variants": ps3_variants,
            "ps4_variants": ps4_variants, "pm6_variants": pm6_variants,
            "seconds": round(time.time() - started, 1), "path": str(out)}
