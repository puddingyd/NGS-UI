"""NGS-UI ACMG rule engine (plan docs/research/NGS_Integrated_Prioritization_Plan_v3.md §5.2).

``evaluate_variant(rows, context)`` scores one genomic variant from its TSV
transcript rows (raw 03_acmg columns merged with the 08 overlay).  It is pure:
reference tables come from ``context.refs`` and thresholds from the versioned
rulebook, so the same inputs always give the same result.

Each criterion ends as ``met`` (with a strength), ``not_met`` or
``not_evaluated`` (data or reference table missing).  Only ``met`` criteria
carry points.  ClinVar never adds points: 3–4★ (or a ClinGen VCEP call) is
adopted, 2★ P/LP sets a floor of 6 points.
"""
from __future__ import annotations

import json
import re
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path

from . import parse as P
from . import transcript_choice
from .refs import References

RULEBOOK_PATH = Path(__file__).with_name("rulebook_v1.json")

CRITERIA_ORDER = (
    "PVS1", "PS1", "PS2", "PS3", "PS4", "PM1", "PM2", "PM3", "PM4", "PM5", "PM6",
    "PP1", "PP2", "PP3", "PP4", "PP5", "BA1", "BS1", "BS2", "BS3", "BS4",
    "BP1", "BP2", "BP3", "BP4", "BP5", "BP6", "BP7",
)
DEFAULT_STRENGTH = {
    "PVS1": "very_strong", "PS1": "strong", "PM1": "moderate", "PM2": "moderate",
    "PM4": "moderate", "PM5": "moderate", "PP2": "supporting", "PP3": "supporting", "BA1": "stand_alone",
    "BS1": "strong", "BP3": "supporting", "BP4": "supporting", "BP7": "supporting",
}
STRENGTH_LABEL = {
    "supporting": "Supporting", "moderate": "Moderate", "strong": "Strong",
    "very_strong": "Very_strong", "stand_alone": "Stand-alone",
}
CLASS_RANGES = {
    "P": ("Pathogenic", 10, None),
    "LP": ("Likely pathogenic", 6, 9),
    "VUS": ("Uncertain significance", 0, 5),
    "LB": ("Likely benign", -6, -1),
    "B": ("Benign", None, -7),
}


@lru_cache(maxsize=4)
def load_rulebook(path: str | None = None) -> dict:
    with open(path or RULEBOOK_PATH, encoding="utf-8") as handle:
        return json.load(handle)


@dataclass
class Context:
    """Per-case inputs that do not live in the variant rows."""

    test_type: str = "WES"
    moi: set | None = None          # OMIM inheritance codes for the gene; None = unknown
    refs: References = field(default_factory=References)
    clinvar: dict | None = None     # override {"category", "stars", "conflict"} (time-split validation)


@dataclass
class Evidence:
    code: str
    status: str                     # met / not_met / not_evaluated
    strength: str | None = None
    reason: str = ""
    points: int = 0

    def as_dict(self) -> dict:
        out = {"code": self.code, "status": self.status, "reason": self.reason}
        if self.status == "met":
            out["strength"] = self.strength
            out["points"] = self.points
        return out


def _met(code: str, strength: str, reason: str, rb: dict) -> Evidence:
    pts = int(rb["points"][strength])
    sign = -1 if code.startswith(("BA", "BS", "BP")) else 1
    return Evidence(code, "met", strength, reason, sign * pts)


def _token(code: str, strength: str) -> str:
    if strength == DEFAULT_STRENGTH.get(code):
        return code
    return f"{code}_{STRENGTH_LABEL[strength]}"


def _class_for(points: int) -> str:
    if points >= 10:
        return "Pathogenic"
    if points >= 6:
        return "Likely pathogenic"
    if points >= 0:
        return "Uncertain significance"
    if points >= -6:
        return "Likely benign"
    return "Benign"


# ── row selection ──────────────────────────────────────────────────────────
def _primary_row(rows: list[dict]) -> dict:
    """The row the SNV card shows by default (transcript_choice): the gene with
    the most severe consequence, then its MANE Select > MANE Plus Clinical >
    canonical transcript.  Card and rule must describe the same gene
    (RNU4ATAC exon inside a CLASP1 intron was shown as RNU4ATAC but evaluated
    as CLASP1)."""
    return transcript_choice.order_rows(rows)[0]


# ── ClinVar ────────────────────────────────────────────────────────────────
def _clinvar(row: dict, ctx: Context) -> dict:
    if ctx.clinvar is not None:
        info = dict(ctx.clinvar)
        info.setdefault("source", "override")
        return info
    if P.text(row.get("CLINVAR_LATEST_SIG")):
        sig, stars, conf, source = (row.get("CLINVAR_LATEST_SIG"), row.get("CLINVAR_LATEST_STARS"),
                                    row.get("CLINVAR_LATEST_SIGCONF"), "ClinVar latest")
    else:
        sig, stars, conf, source = (row.get("CLINVAR_SIG"), row.get("CLINVAR_STARS"),
                                    row.get("CLINVAR_SIGCONF"), "ClinVar")
    category = P.clinvar_category(sig)
    star_value = P.first_number(stars)
    return {
        "category": None if category == "CONFLICT" else category,
        "stars": int(star_value) if star_value is not None else 0,
        "conflict": category == "CONFLICT" or bool(P.text(conf)),
        "source": source,
        "significance": P.text(sig),
    }


def _plp_supported(clinvar: dict, expert: str | None) -> bool:
    if expert in ("P", "LP"):
        return True
    return (clinvar.get("category") in ("P", "LP") and not clinvar.get("conflict")
            and int(clinvar.get("stars") or 0) >= 2)


# ── frequency ──────────────────────────────────────────────────────────────
AF_SOURCE_LABEL = {
    "GNOMAD_E_AF": "gnomAD 4.1 外顯子",
    "GNOMAD_E_EAS_AF": "gnomAD 4.1 外顯子東亞",
    "GNOMAD_E_AF_DBNSFP": "gnomAD 2.1.1 外顯子",
    "GNOMAD_E_EAS_AF_DBNSFP": "gnomAD 2.1.1 外顯子東亞",
    "GNOMAD_G_AF": "gnomAD 4.1 基因體",
    "GNOMAD41_JOINT_AF": "gnomAD 4.1 joint",
    "GNOMAD41_JOINT_EAS_AF": "gnomAD 4.1 joint 東亞",
    "INHOUSE_AF": "院內",
}


def _frequency(row: dict, rb: dict, *, use_fallback: bool = True) -> dict:
    """Largest population AF of the variant.

    ``frequency.fallback_sources`` (v10.129, unset = all sources count alike)
    names columns used only when no other large source has a value: gnomAD
    2.1.1 exomes (dbNSFP) are mostly contained in gnomAD 4.1, with a smaller
    East Asian sample (about 9,000 people), and taking the maximum of several
    overlapping small-count estimates lifts rare variants above the PM2 limit.
    A mapping ``{column: [replacement columns]}`` (v10.130) drops each column
    only when one of its own replacements has a value, population by population:
    gnomAD 2.1.1 East Asian is dropped only when gnomAD 4.1 has an East Asian AF.
    ``use_fallback=False`` ignores the setting (every source counts)."""
    cfg = rb["frequency"]
    fallback = cfg.get("fallback_sources") if use_fallback else None
    gnomad = {}
    for col in cfg["large_sources"]:
        vals = P.numbers(row.get(col))
        if vals:
            gnomad[col] = max(vals)
    if isinstance(fallback, dict):
        drop = {col for col, repl in fallback.items() if col in gnomad and any(r in gnomad for r in repl or ())}
        gnomad = {col: v for col, v in gnomad.items() if col not in drop}
    elif fallback and any(col not in set(fallback) for col in gnomad):
        gnomad = {col: v for col, v in gnomad.items() if col not in set(fallback)}
    inhouse_af = P.first_number(row.get("INHOUSE_AF"))
    inhouse_ac = P.first_number(row.get("INHOUSE_AC"))
    inhouse_an = P.first_number(row.get("INHOUSE_AN"))
    inhouse_ok = (inhouse_af is not None and inhouse_an is not None and inhouse_ac is not None
                  and inhouse_an >= cfg["inhouse_min_an"] and inhouse_ac >= cfg["inhouse_min_ac"])
    values = list(gnomad.values()) + ([inhouse_af] if inhouse_ok else [])
    max_af = max(values) if values else None
    source = ""
    if max_af:
        source = ("INHOUSE_AF" if inhouse_ok and inhouse_af == max_af
                  else next((c for c, v in gnomad.items() if v == max_af), ""))
    return {
        "max_af": max_af,
        "max_source": source,
        "gnomad_max": max(gnomad.values()) if gnomad else None,
        "inhouse_af": inhouse_af,
        "inhouse_an": inhouse_an,
        "inhouse_used": inhouse_ok,
        "sources": gnomad,
    }


def frequency_pair(row: dict, rb: dict) -> tuple[dict, dict]:
    """(AF for BA1 / BS1, AF for PM2).  ``frequency.fallback_scope`` "pm2"
    (v10.129) applies ``fallback_sources`` to PM2 only: BA1 / BS1 still take
    every source, so a variant common in the older East Asian sample keeps BS1."""
    if (rb["frequency"].get("fallback_scope") or "all") == "pm2":
        return _frequency(row, rb, use_fallback=False), _frequency(row, rb)
    freq = _frequency(row, rb)
    return freq, freq


def _af_text(max_af, freq: dict) -> str:
    """Max AF with the database it came from, e.g. 0.00028（gnomAD 2.1.1 外顯子東亞）."""
    label = AF_SOURCE_LABEL.get((freq or {}).get("max_source") or "", "")
    return f"{_fmt_af(max_af)}（{label}）" if label else _fmt_af(max_af)


def _ad_like(ctx: Context, rb: dict) -> bool | None:
    if not ctx.moi:
        return None
    codes = P.moi_codes(ctx.moi)
    return codes.issubset(set(rb["frequency"]["ad_like_moi"]))


def _xlinked_recessive(ctx: Context, rb: dict) -> bool:
    """OMIM lists only X-linked recessive (or unspecified X-linked) inheritance.

    Female carriers are unaffected, so the variant may sit in population data
    at a low frequency; PM2 then uses ``pm2_xlinked_max`` instead of 0.  The
    annotation has no hemizygote (male) counts, so the threshold is on the
    overall AF."""
    codes = P.moi_codes(ctx.moi) if ctx.moi else set()
    return bool(codes) and codes <= set(rb["frequency"].get("pm2_xlinked_moi") or ())


def _recessive_only(ctx: Context) -> bool:
    """OMIM lists only autosomal recessive inheritance for the gene."""
    return bool(ctx.moi) and P.moi_codes(ctx.moi) <= {"AR"}


def gene_af_limit(ctx: Context, rb: dict, gene: str, key: str, row: dict | None = None,
                  cfg: dict | None = None) -> dict | None:
    """Gene-specific frequency reference (rulebook ``frequency.gene_threshold``).

    How common a disease allele can be depends on the disorder: the k-th most
    common ClinVar P/LP variant of the gene (gnomAD AF on the engine's max-AF
    scale) shows it.  The variant being scored is left out so a known
    pathogenic variant cannot set its own threshold; ``rank`` 2 keeps a single
    misclassified common variant from raising the gene's threshold.  None when
    disabled, the table is not loaded or the gene has fewer than
    ``min_variants`` qualifying variants."""
    if cfg is None:
        cfg = rb["frequency"].get("gene_threshold") or {}
    if not cfg.get("enabled") or not gene:
        return None
    if gene in set(cfg.get("exclude_genes") or ()):
        return None                    # gnomAD AF unreliable for the gene (e.g. pseudogene conversion)
    lookup = getattr(ctx.refs, "gene_plp_af", None)
    rows = lookup(gene) if lookup else None
    if not rows:
        return None
    min_stars = int(cfg.get("min_stars", 1))
    lof = None
    by_class = cfg.get("by_class")
    if by_class and row is not None:
        # loss-of-function and other variants are compared with P/LP of their own class:
        # FLG's common truncating alleles say nothing about how common a benign missense can be.
        # "3" also separates protein-changing (missense, in-frame) from noncoding / synonymous.
        lof = variant_class(row, three=str(by_class) == "3")
        if lof in ("coding", "noncoding") and not any("kind" in r for r in rows[:1]):
            lof = None                                   # table without classes: whole gene
        elif isinstance(lof, bool) and not any("lof" in r for r in rows[:1]):
            lof = None
        classes = cfg.get("classes")
        if classes and isinstance(lof, str) and lof not in classes:
            return None                # e.g. noncoding: hypomorphic / variable-penetrance P/LP (CFTR 5T)
    pool, keys = _qualified_plp(rows, min_stars, lof)
    n = len(pool) - (key in keys)
    if n < int(cfg.get("min_variants", 10)):
        return None
    rank = max(1, int(cfg.get("rank", 2)))
    ref = None
    seen = 0
    for item in pool:
        if item.get("variant_key") == key:
            continue
        seen += 1
        if seen == rank:
            ref = item
            break
    if ref is None:
        return None
    value = min(float(ref.get("af") or 0), float(cfg.get("cap", rb["frequency"]["ba1"])))
    if value <= 0:
        return None
    return {"value": value, "rank": rank, "n": n, "min_stars": min_stars, "lof": lof,
            "variant": ref.get("variant_key") or "", "name": ref.get("name") or ""}


_QUALIFIED: dict = {}


_PROTEIN_CHANGE = P.MISSENSE | P.INFRAME | P.STOP_LOST | {"protein_altering_variant"}


def variant_class(row: dict, three: bool = False):
    """bool (loss of function or not) for the two-class split; "lof" / "coding" /
    "noncoding" for the three-class split."""
    csq = P.consequences(row.get("CONSEQUENCE"))
    if csq & P.LOF_CONSEQUENCES:
        return "lof" if three else True
    if not three:
        return False
    return "coding" if csq & _PROTEIN_CHANGE else "noncoding"


def _plp_matches(r: dict, cls) -> bool:
    if cls is None:
        return True
    if isinstance(cls, bool):
        return bool(r.get("lof")) == cls
    return r.get("kind") == cls


def _qualified_plp(rows: list, min_stars: int, lof=None) -> tuple[list, frozenset]:
    """Rows with ≥min_stars (and of the given class), highest AF first, and their keys;
    cached per gene list object."""
    cache_key = (id(rows), min_stars, lof)
    hit = _QUALIFIED.get(cache_key)
    if hit is not None and hit[0] is rows:
        return hit[1], hit[2]
    pool = sorted((r for r in rows if int(r.get("stars") or 0) >= min_stars and _plp_matches(r, lof)),
                  key=lambda r: (-float(r.get("af") or 0), r.get("variant_key") or ""))
    keys = frozenset(r.get("variant_key") for r in pool)
    if len(_QUALIFIED) > 20000:
        _QUALIFIED.clear()
    _QUALIFIED[cache_key] = (rows, pool, keys)
    return pool, keys


def _gene_af_text(gene: str, limit: dict) -> str:
    name = limit["name"].split(" (")[0] if limit["name"] else limit["variant"]
    kind = {True: "功能喪失型 ", False: "非功能喪失型 ", "lof": "功能喪失型 ",
            "coding": "改變蛋白質（非截斷）的 ", "noncoding": "非編碼或同義 "}.get(limit.get("lof"), "")
    return (f"{gene} 已知致病變異頻率：{limit['n']} 個 ClinVar ≥{limit['min_stars']}★ {kind}P/LP 中"
            f"第 {limit['rank']} 高 {_fmt_af(limit['value'])}（{name}）")


def frequency_limits(ctx: Context, rb: dict, gene: str, key: str, spec: dict | None = None,
                     row: dict | None = None) -> dict:
    """BS1 threshold and PM2 limit for a variant, with where each comes from.

    Order: ClinGen VCEP specification → gene-specific (``gene_threshold``,
    only above the default unless ``only_raise`` is false) → inheritance
    default."""
    cfg = rb["frequency"]
    spec = spec if spec is not None else gene_spec(ctx, rb, gene)
    vlabel = _vcep_label(spec)
    ad_like = _ad_like(ctx, rb)
    recessive = _recessive_only(ctx)
    gene_cfg = cfg.get("gene_threshold") or {}
    only_raise = gene_cfg.get("only_raise", True)
    glimit = gene_af_limit(ctx, rb, gene, key, row)
    out = {"ad_like": ad_like, "recessive": recessive, "gene_limit": glimit}

    bs1 = _vcep_threshold(spec, "bs1", ad_like, recessive)
    out["bs1_source"] = "vcep" if bs1 is not None else "default"
    out["bs1_from"] = f"（{vlabel}）" if bs1 is not None else ""
    if bs1 is None:
        bs1 = cfg["bs1_ad_like"] if ad_like else cfg["bs1_other"]
        out["bs1_default"] = bs1
        if glimit:
            value = glimit["value"] * float(gene_cfg.get("bs1_factor", 1.0))
            if value > bs1 or not only_raise:
                bs1, out["bs1_source"] = value, "gene"
    out["bs1"] = bs1

    pm2 = _vcep_threshold(spec, "pm2", ad_like, recessive)
    out["pm2_source"] = "vcep" if pm2 is not None else "default"
    out["pm2_from"] = f"（{vlabel}）" if pm2 is not None else ""
    out["xlr"] = False
    if pm2 is None:
        xlr = _xlinked_recessive(ctx, rb) and "pm2_xlinked_max" in cfg
        out["xlr"] = xlr
        pm2 = (cfg["pm2_xlinked_max"] if xlr
               else cfg["pm2_ad_like_max"] if ad_like
               else cfg.get("pm2_recessive_max", cfg["pm2_other_max"]) if recessive
               else cfg["pm2_other_max"])
        out["pm2_from"] = ("（X 性聯隱性，女性可帶因）" if xlr
                           else "（隱性遺傳）" if recessive and not ad_like else "")
        imprint = imprinted_limit(rb, gene) if ad_like and not xlr else None
        if imprint and imprint["value"] > pm2:
            pm2, out["pm2_source"] = imprint["value"], "imprinted"
            out["pm2_from"] = imprint["text"]
        if glimit:
            ratio = float(gene_cfg.get("pm2_ratio", 0.1))
            value = min(glimit["value"] * ratio, out["bs1"])
            if ratio > 0 and (value > pm2 or not only_raise):
                pm2, out["pm2_source"] = value, "gene"
                out["pm2_from"] = f"（{_gene_af_text(gene, glimit)} × {ratio:g}）"
        if recessive and not ad_like and not xlr:
            band = recessive_supporting_limit(ctx, rb, gene, key, pm2, out["bs1"])
            if band:
                out["pm2_supporting"], out["pm2_supporting_from"] = band["value"], band["text"]
    out["pm2"] = pm2
    return out


def recessive_supporting_limit(ctx: Context, rb: dict, gene: str, key: str, pm2: float, bs1: float) -> dict | None:
    """Upper end of a PM2_Supporting band above the recessive PM2 limit
    (``frequency.recessive_supporting``, v10.129, off until validated).

    In an autosomal recessive disorder carriers are healthy, so a pathogenic
    allele can be about as common as the gene's known pathogenic alleles.
    ClinGen expert panels set recessive PM2 limits from 0.002 % to 0.1 %
    (CEP290 0.06 %, GAA / ACADVL 0.1 %), so a single 0.02 % limit is too strict
    for some genes.  Band top = the larger of ``max`` (flat) and the
    ``gene.rank``-th highest gnomAD AF of the gene's ClinVar P/LP (any variant
    class, the scored variant left out, ≥``gene.min_variants``) × ``gene.ratio``;
    never above ``cap`` or BS1.  None when off or not above the PM2 limit.
    Origin: NPHP3 c.2369T>C (max AF 0.028 %, Franklin PM2 at its gene
    threshold 0.05 %; known NPHP3 P/LP reach 0.03 %)."""
    cfg = (rb.get("frequency") or {}).get("recessive_supporting") or {}
    if not cfg.get("enabled"):
        return None
    value, text = 0.0, ""
    if cfg.get("max"):
        value, text = float(cfg["max"]), f"隱性遺傳 Supporting 上限 {_fmt_af(float(cfg['max']))}"
    gcfg = cfg.get("gene") or {}
    if gcfg.get("enabled"):
        glimit = gene_af_limit(ctx, rb, gene, key, None, cfg=dict(gcfg, by_class=None, classes=[]))
        ratio = float(gcfg.get("ratio", 1.0))
        if glimit and glimit["value"] * ratio > value:
            value = glimit["value"] * ratio
            text = f"{_gene_af_text(gene, glimit)} × {ratio:g}"
    cap = cfg.get("cap")
    if cap is not None:
        value = min(value, float(cap))
    value = min(value, bs1)
    if value <= pm2:
        return None
    return {"value": value, "text": f"（隱性遺傳；{text}）"}


IMPRINT_ORIGIN = {"paternal": "父源表現", "maternal": "母源表現"}


def imprinted_limit(rb: dict, gene: str) -> dict | None:
    """PM2 limit for an imprinted dominant gene (``frequency.imprinted``, v10.113).

    Only one parental allele causes disease, so at most half of the carriers
    are affected and a pathogenic allele may be twice as common as for a
    fully penetrant dominant gene: limit = ``pm2_max`` when given, else
    ``pm2_ad_like_max`` × ``pm2_factor``.  BS1 is unchanged; a higher gene
    threshold still wins."""
    cfg = (rb.get("frequency") or {}).get("imprinted") or {}
    if not cfg.get("enabled") or not gene:
        return None
    genes = {str(g).upper(): o for g, o in (cfg.get("genes") or {}).items()}
    origin = genes.get(str(gene).upper())
    if origin is None:
        return None
    factor = float(cfg.get("pm2_factor", 2.0))
    if cfg.get("pm2_max") is not None:
        value, how = float(cfg["pm2_max"]), ""
    else:
        value, how = float(rb["frequency"]["pm2_ad_like_max"]) * factor, f"，顯性上限 × {factor:g}"
    if value <= 0:
        return None
    label = IMPRINT_ORIGIN.get(str(origin).lower(), str(origin))
    return {"value": value, "origin": origin, "text": f"（印記基因，{label}{how}）"}


def gene_spec(ctx: Context, rb: dict, gene: str) -> dict:
    """The gene's ClinGen VCEP specification, ``{}`` when it has none or when the
    rulebook does not use them (``vcep.enabled`` false, v1.24).

    Off: the general rules decide every criterion of these genes too.  A
    ClinGen expert-panel *classification* of the variant itself
    (``CLINGEN_VCEP_CLASS``) is unrelated and still adopted."""
    if not (rb.get("vcep") or {}).get("enabled", True):
        return {}
    return ctx.refs.vcep(gene) or {}


def _vcep_label(spec: dict) -> str:
    if not spec:
        return ""
    name = (spec.get("vcep") or "VCEP").replace("Variant Curation Expert Panel", "VCEP").strip()
    ident = " ".join(x for x in (spec.get("svi"), f"v{spec['version']}" if spec.get("version") else "") if x)
    return f"ClinGen {name}（{ident}）" if ident else f"ClinGen {name}"


def _vcep_allows(spec: dict, code: str) -> bool:
    """False only when the VCEP marks every strength of ``code`` not applicable."""
    criteria = (spec or {}).get("criteria") or {}
    return code not in criteria or bool(criteria[code])


def _vcep_threshold(spec: dict, name: str, ad_like, recessive: bool):
    """Frequency threshold from a VCEP specification.

    Specifications that write separate dominant / recessive values (the hearing
    loss panel: BS1 0.02 % / 0.3 %) are picked by inheritance.  Genes with both
    dominant and recessive disorders, or unknown inheritance, take the
    recessive (more lenient) value, the same rule as the general thresholds
    (v1.16; before, they took the plain key, i.e. the strictest dominant BS1 /
    PM2 next to the recessive BA1 — GJB2 got BS1 above 0.02 %)."""
    thr = (spec or {}).get("thresholds") or {}
    if ad_like and f"{name}_ad" in thr:
        return thr[f"{name}_ad"]
    if not ad_like and f"{name}_ar" in thr:
        return thr[f"{name}_ar"]
    if name in thr:
        return thr[name]
    if name == "bs1":
        return (spec or {}).get("bs1")          # older spec format
    return None


def _apply_vcep(evidence: list, spec: dict, rb: dict) -> None:
    """Drop criteria the VCEP does not use for this gene; cap strengths above its maximum."""
    criteria = (spec or {}).get("criteria") or {}
    if not criteria:
        return
    label = _vcep_label(spec)
    rank = {"supporting": 1, "moderate": 2, "strong": 3, "very_strong": 4, "stand_alone": 5}
    for e in evidence:
        if e.status != "met" or e.code in ("BA1",) or e.code not in criteria:
            continue
        allowed = criteria[e.code]
        if not allowed:
            e.status, e.points = "not_met", 0
            e.reason += f"（{label} 規格不使用 {e.code}）"
            continue
        top = max(allowed, key=lambda k: rank.get(k, 0))
        if rank.get(e.strength, 0) > rank.get(top, 0):
            sign = -1 if e.code.startswith(("BA", "BS", "BP")) else 1
            e.reason += f"（{label} 規格最高 {STRENGTH_LABEL[top]}，原為 {STRENGTH_LABEL[e.strength]}）"
            e.strength, e.points = top, sign * int(rb["points"][top])


def _pm2_with_pvs1(evidence: list, rb: dict) -> None:
    """PVS1 (Very strong) + PM2_Moderate would reach Pathogenic (10 points) on its
    own; PM2 then counts as Supporting so that the pair stays Likely pathogenic.
    From rule v1.22 only next to a Very strong PVS1 (``pm2.with_pvs1_min_strength``):
    with PVS1_Strong / Moderate the pair cannot reach Pathogenic, so PM2 keeps
    its strength.  Without the key, any met PVS1 downgrades PM2 (v1.21 and before)."""
    pm2cfg = rb.get("pm2") or {}
    target = pm2cfg.get("with_pvs1_strength")
    rank = {"supporting": 1, "moderate": 2, "strong": 3, "very_strong": 4}
    floor = rank.get(pm2cfg.get("with_pvs1_min_strength") or "supporting", 1)
    if not target or not any(e.code == "PVS1" and e.status == "met" and rank.get(e.strength, 0) >= floor
                             for e in evidence):
        return
    for e in evidence:
        if e.code == "PM2" and e.status == "met" and rank.get(e.strength, 0) > rank.get(target, 0):
            e.reason += f"（與 PVS1 同時成立，以 {STRENGTH_LABEL[target]} 計，避免只靠這兩條就達致病）"
            e.strength, e.points = target, int(rb["points"][target])


def _fmt_af(value) -> str:
    return "缺值" if value is None else f"{value:.5g}"


def _recurrence(row: dict, key: str, ctx: Context, rb: dict, freq: dict, protected: bool) -> tuple[str | None, str | None]:
    """(guard reason, not-evaluated note).  Guard only blocks PVS1/PM2."""
    cfg = rb["recurrence"]
    gnomad = freq["gnomad_max"]
    if ctx.test_type.upper().startswith("WES"):
        result = ctx.refs.wes_recurrence(key)
        if result is None:
            return None, "WES 出現次數表未載入"
        count, patients = result
        if patients < cfg["wes_min_patients"]:
            return None, f"WES 出現次數表只有 {patients} 位病人（滿 {cfg['wes_min_patients']} 位才啟用）"
        frac = count / patients if patients else 0.0
        if frac < cfg["wes_fraction"]:
            return None, None
        inhouse_af = frac / 2.0
        detail = f"院內 WES {count}/{patients} 位病人（{frac:.1%}）"
    else:
        af, an = freq["inhouse_af"], freq["inhouse_an"]
        if af is None or an is None or an < cfg["wgs_min_an"] or af < cfg["wgs_inhouse_af"]:
            return None, None
        inhouse_af = af
        detail = f"院內 AF {af:.3g}（AN {int(an)}）"
    if gnomad is not None and gnomad >= inhouse_af * cfg["gnomad_ratio"]:
        return None, None
    if protected:
        return None, None
    return f"{detail}，gnomAD {_fmt_af(gnomad)}：院內重複出現，疑似假象或東亞常見變異", None


# ── PVS1 ───────────────────────────────────────────────────────────────────
def _pvs1(rows: list[dict], row: dict, ctx: Context, rb: dict, recurrent: str | None) -> tuple[Evidence | None, bool]:
    """Returns (evidence or None if not a LoF variant, splice_fallback)."""
    csq = P.consequences(row.get("CONSEQUENCE"))
    lof = csq & P.LOF_CONSEQUENCES
    if not lof:
        others = [r for r in rows if r is not row and P.consequences(r.get("CONSEQUENCE")) & P.LOF_CONSEQUENCES]
        if others:
            tx = ", ".join(sorted({P.text(r.get("TRANSCRIPT")) for r in others}))
            return Evidence("PVS1", "not_met", reason=f"只在非報告轉錄本（{tx}）造成功能喪失"), False
        return None, False
    if recurrent:
        return Evidence("PVS1", "not_evaluated", reason=recurrent), False
    notes = []
    if P.text(row.get("TRANSCRIPT_TYPE")).upper() not in P.MANE_TYPES:
        notes.append("非 MANE 轉錄本")
    splice_only = bool(lof & P.CANONICAL_SPLICE) and not (lof & (P.NONSENSE | P.FRAMESHIFT | P.START_LOST))
    if splice_only:
        hit = P.canonical_splice_hit(row.get("HGVS_C"))
        if hit is False:
            return Evidence("PVS1", "not_met",
                            reason=f"HGVS 寫法（{P.text(row.get('HGVS_C'))}）不在 ±1、2，剪接位未改變；改用剪接預測"), True
        if hit is None:
            notes.append("HGVS 無法解析，依 consequence 判斷")
    loftee = P.text(row.get("LOFTEE")).upper()
    lfilter = P.text(row.get("LOFTEE_FILTER")).upper()
    end_trunc = False
    if loftee == "LC":
        if "ANC_ALLELE" in lfilter:
            return Evidence("PVS1", "not_met", reason="LOFTEE LC：參考序列為祖先型（ANC_ALLELE）"), False
        if any(f in lfilter for f in ("NON_CAN_SPLICE", "NAGNAG_SITE", "3UTR_SPLICE", "5UTR_SPLICE")):
            return Evidence("PVS1", "not_met", reason=f"LOFTEE LC（{lfilter}）：改用剪接預測"), True
        if any(f in lfilter for f in ("INCOMPLETE_CDS", "EXON_INTRON_UNDEF", "SMALL_INTRON")):
            return Evidence("PVS1", "not_evaluated", reason=f"LOFTEE LC（{lfilter}）：轉錄本結構不完整"), False
        end_trunc = "END_TRUNC" in lfilter
    gene = P.text(row.get("GENE"))
    mechanism = ctx.refs.lof_mechanism(gene)
    if mechanism is None:
        reason = ("功能喪失機轉基因表未載入" if "lof_genes" not in ctx.refs.available
                  else f"{gene}：功能喪失機轉未確立（ClinGen 未評估，ClinVar 致病截斷變異不足）")
        return Evidence("PVS1", "not_evaluated", reason=reason), False
    if mechanism[0] != "yes":
        return Evidence("PVS1", "not_met", reason=f"{gene}：{mechanism[1]}"), False
    basis = [mechanism[1]] + notes
    if lof & P.START_LOST and not (lof & (P.NONSENSE | P.FRAMESHIFT)):
        return _met("PVS1", "moderate", "；".join(["起始密碼子喪失"] + basis), rb), False
    pos, length = P.fraction(row.get("PROTEIN_POSITION"))
    cut = rb["pvs1"]["truncation_fraction"]
    if lof & (P.NONSENSE | P.FRAMESHIFT):
        nmd = _nmd_from_exons(row, ctx, rb)
        if nmd is not None:
            escape, why = nmd
        elif end_trunc:
            escape, why = True, "LOFTEE END_TRUNC（截在尾端）"
        elif "NMD" in row:
            escape = bool(P.text(row.get("NMD")))
            why = "預測逃過 NMD" if escape else "預測會被 NMD 降解"
        else:
            exon, total = P.fraction(row.get("EXON"))
            if not exon or not total:
                return Evidence("PVS1", "not_evaluated", reason="缺 NMD 與 exon 資訊"), False
            escape = exon == total
            why = ("缺 NMD 欄位，依 exon 位置推估：" + ("最後一個 exon，逃過 NMD" if escape else "會被 NMD 降解"))
        if not escape:
            return _met("PVS1", "very_strong", "；".join([why] + basis), rb), False
        return _truncation_strength(gene, pos, length, cut, [why] + basis, ctx, rb), False
    # canonical splice site (passed the HGVS check)
    intron, _total = P.fraction(row.get("INTRON"))
    skipped = None
    if intron:
        skipped = intron if "splice_donor_variant" in lof else intron + 1
    info = ctx.refs.exon_skip(P.text(row.get("TRANSCRIPT")), skipped) if skipped else None
    if info is None:
        return _met("PVS1", "strong", "；".join(["剪接位變異，未確認跳過 exon 後是否 frameshift，保守給 Strong"] + basis), rb), False
    if info.get("frameshift") and not info.get("last_exon"):
        return _met("PVS1", "very_strong", "；".join([f"跳過 exon {skipped} 造成 frameshift，預測 NMD"] + basis), rb), False
    fraction_removed = float(info.get("fraction") or 0.0)
    strength = "strong" if fraction_removed > cut else "moderate"
    return _met("PVS1", strength, "；".join([f"跳過 exon {skipped}（in-frame 或逃過 NMD），移除約 {fraction_removed:.0%} 蛋白質"] + basis), rb), False


def _nmd_from_exons(row: dict, ctx: Context, rb: dict) -> tuple[bool, str] | None:
    """(escapes NMD, reason) from the MANE exon structure (ClinGen SVI 2018 PVS1).

    The premature stop escapes NMD in the last exon or within the 3'-most
    ``nmd_window`` (50) nt of the penultimate exon; otherwise NMD is predicted.
    Counted from the first base of the new stop codon to the last base of the
    penultimate exon.  The VEP NMD plugin is not used first: it flags 52 nt
    (inclusive ±51), uses the variant rather than the new stop of a frameshift
    and treats the first 100 coding bases as escaping, which SVI does not.
    None when the transcript or the stop position is unknown (caller falls back)."""
    lengths = ctx.refs.cds_exons(P.text(row.get("TRANSCRIPT")))
    codon = P.ptc_codon(row.get("HGVS_P"))
    if not lengths or not codon:
        return None
    window = int(rb["pvs1"].get("nmd_window", 50))
    if len(lengths) == 1:
        return True, "單一 exon 轉錄本，預測逃過 NMD"
    ptc = 3 * codon - 2
    junction = sum(lengths[:-1])            # c. position of the last coding base before the last junction
    if ptc > junction:
        if not lengths[-1]:
            return None                     # beyond the CDS: inconsistent with this transcript
        return True, "新的終止密碼子在最後一個 exon，預測逃過 NMD"
    distance = junction - ptc + 1
    if distance > window:
        return False, f"預測會被 NMD 降解（新的終止密碼子距最後一個 exon 交界 {distance} nt，>{window} nt）"
    if not lengths[-1]:
        return None                         # last exon is all UTR: distance also includes UTR not stored
    return True, f"新的終止密碼子在倒數第二個 exon 最後 {distance} nt（≤{window} nt），預測逃過 NMD"


def _truncation_strength(gene, pos, length, cut, basis, ctx, rb) -> Evidence:
    if not pos or not length:
        return Evidence("PVS1", "not_evaluated", reason="逃過 NMD，但缺蛋白質位置，無法判斷截斷比例")
    downstream = ctx.refs.truncating_downstream(gene, pos)
    if downstream:
        return _met("PVS1", "strong", "；".join(basis + ["下游有 ClinVar 致病截斷變異（重要區域）"]), rb)
    removed = (length - pos) / length
    note = [] if downstream is not None else ["截斷變異位置表未載入"]
    if removed > cut:
        return _met("PVS1", "strong", "；".join(basis + [f"移除約 {removed:.0%} 蛋白質"] + note), rb)
    return _met("PVS1", "moderate", "；".join(basis + [f"只移除約 {removed:.0%} 蛋白質"] + note), rb)


# ── computational evidence ────────────────────────────────────────────────
def _splice_score(row: dict) -> tuple[float | None, str]:
    spliceai = P.max_abs(row.get("SPLICEAI_MAX"))
    if spliceai is not None:
        return spliceai, "SpliceAI"
    pangolin = P.max_abs(row.get("PANGOLIN_SCORE"))
    if pangolin is not None:
        return pangolin, "Pangolin"
    return None, ""


def _missense(row: dict, rb: dict, splice: float | None, splice_tool: str) -> Evidence | None:
    if not (P.consequences(row.get("CONSEQUENCE")) & P.MISSENSE):
        return None
    cfg, bp4_max = rb["missense"], rb["splicing"]["bp4_max"]
    pknn = P.text(row.get(cfg["primary"]))
    llr = P.first_number(row.get("PKNN_LLR"))
    code = strength = None
    if pknn:
        m = re.match(r"^(PP3|BP4)(?:[_-](supporting|moderate|strong|very[_-]?strong))?$", pknn, re.I)
        if not m:
            return Evidence("PP3", "not_met", reason=f"P-KNN 不確定（{pknn}），不換工具")
        code, strength = m.group(1).upper(), (m.group(2) or "supporting").lower().replace("-", "_")
        tool = f"P-KNN {pknn}"
    elif llr is not None:
        return Evidence("PP3", "not_met", reason=f"P-KNN 不確定（LLR {llr:g}），不換工具")
    else:
        values = P.numbers(row.get(cfg["fallback"]))
        if not values:
            return Evidence("PP3", "not_evaluated", reason="缺 missense 預測分數（P-KNN、BayesDel）")
        low, high = min(values), max(values)
        for threshold, label in cfg["bayesdel_pp3"]:
            if low >= threshold:
                code, strength = "PP3", label
                break
        if code is None:
            for threshold, label in cfg["bayesdel_bp4"]:
                if high <= threshold:
                    code, strength = "BP4", label
                    break
        if code is None:
            return Evidence("PP3", "not_met", reason=f"BayesDel_noAF 不確定（{low:g}～{high:g}）")
        tool = f"BayesDel_noAF {low:g}" if code == "PP3" else f"BayesDel_noAF {high:g}"
    if code == "BP4":
        if splice is None:
            return Evidence("BP4", "not_met", reason=f"{tool} 偏良性，但缺剪接預測，不給 BP4")
        if splice > bp4_max:
            return Evidence("BP4", "not_met", reason=f"{tool} 偏良性，但 {splice_tool} {splice:g} 預測影響剪接")
    return _met(code, strength, f"missense：{tool}", rb)


def _splicing(row: dict, rb: dict, splice: float | None, tool: str, splice_fallback: bool) -> Evidence | None:
    csq = P.consequences(row.get("CONSEQUENCE"))
    canonical = bool(csq & P.CANONICAL_SPLICE)
    if canonical and not splice_fallback:
        return None
    relevant = csq & (P.INTRONIC | P.SYNONYMOUS | P.MISSENSE | P.CANONICAL_SPLICE)
    if splice is None:
        return Evidence("PP3", "not_evaluated", reason="缺剪接預測（SpliceAI、Pangolin）") if relevant else None
    cfg = rb["splicing"]
    if splice >= cfg["pp3_min"]:
        return _met("PP3", "supporting", f"剪接：{tool} {splice:g} ≥ {cfg['pp3_min']}", rb)
    if splice <= cfg["bp4_max"] and (csq & (P.INTRONIC | P.SYNONYMOUS)) and not (csq & P.MISSENSE):
        return _met("BP4", "supporting", f"剪接：{tool} {splice:g} ≤ {cfg['bp4_max']}", rb)
    return None


def _bp7(row: dict, rb: dict, splice: float | None, tool: str) -> Evidence | None:
    csq = P.consequences(row.get("CONSEQUENCE"))
    cfg = rb["splicing"]
    synonymous = bool(csq & P.SYNONYMOUS)
    deep = bool(csq & P.INTRONIC) and P.deep_intronic(row.get("HGVS_C"), cfg["deep_intron_donor"], cfg["deep_intron_acceptor"])
    if not (synonymous or deep):
        return None
    where = "同義變異" if synonymous else "深層內含子"
    if splice is None:
        return Evidence("BP7", "not_evaluated", reason=f"{where}，缺剪接預測")
    if splice > cfg["bp4_max"]:
        return Evidence("BP7", "not_met", reason=f"{where}，{tool} {splice:g} 預測影響剪接")
    phylop = P.first_number(row.get("PHYLOP100"))
    limit = rb["conservation"]["phylop_not_conserved_below"]
    if phylop is None:
        if rb["splicing"].get("bp7_without_phylop"):
            return _met("BP7", "supporting", f"{where}；{tool} {splice:g}；缺 phyloP，只依剪接預測", rb)
        return Evidence("BP7", "not_evaluated", reason=f"{where}，缺 phyloP")
    if phylop >= limit:
        return Evidence("BP7", "not_met", reason=f"{where}，位置保守（phyloP {phylop:g}）")
    return _met("BP7", "supporting", f"{where}；{tool} {splice:g}；phyloP {phylop:g}", rb)


def _inframe(row: dict, rb: dict) -> Evidence | None:
    csq = P.consequences(row.get("CONSEQUENCE"))
    if csq & P.STOP_LOST:
        return _met("PM4", "moderate", "stop-loss，蛋白質延長", rb)
    if not (csq & P.INFRAME):
        return None
    if "GIAB_STRATA" not in row:
        return _met("PM4", "moderate", "in-frame indel（未確認是否位於重複區）", rb)
    repeat = P.giab_labels(row.get("GIAB_STRATA")) & {"tandem_repeat", "homopolymer"}
    if not repeat:
        return _met("PM4", "moderate", "in-frame indel，不在重複區", rb)
    phylop = P.first_number(row.get("PHYLOP100"))
    limit = rb["conservation"]["phylop_not_conserved_below"]
    if phylop is not None and phylop < limit:
        return _met("BP3", "supporting", f"in-frame indel 位於重複區（{','.join(sorted(repeat))}），位置不保守", rb)
    return Evidence("PM4", "not_met", reason=f"in-frame indel 位於重複區（{','.join(sorted(repeat))}）")


def _same_residue(row: dict, ctx: Context, key: str, rb: dict) -> Evidence | None:
    if not (P.consequences(row.get("CONSEQUENCE")) & P.MISSENSE):
        return None
    parsed = P.hgvs_p(row.get("HGVS_P"))
    if parsed is None:
        return Evidence("PS1", "not_evaluated", reason="無法解析 HGVS_P")
    ref_aa, pos, alt = parsed
    gene = P.text(row.get("GENE"))
    entries = ctx.refs.clinvar_missense(gene, pos)
    if entries is None:
        return Evidence("PS1", "not_evaluated", reason="ClinVar 蛋白質位置表未載入")
    entries = [e for e in entries if e.get("variant_key") != key and not e.get("splicing")]
    ps1_min = int((rb.get("ps1") or {}).get("min_stars", 2))
    pm5_min = int((rb.get("pm5") or {}).get("min_stars", 2))
    same = [e for e in entries if e.get("alt_aa") == alt and int(e.get("stars") or 0) >= ps1_min]
    if same:
        return _met("PS1", "strong", f"與 ClinVar ≥{ps1_min}★ 致病變異 {same[0].get('variant_key')} 造成相同胺基酸改變 p.{ref_aa}{pos}{alt}", rb)
    other = [e for e in entries if e.get("alt_aa") != alt and int(e.get("stars") or 0) >= pm5_min]
    if other:
        # Entries from schema-1 tables have no category: treat as pathogenic (previous behaviour).
        pathogenic = [e for e in other if e.get("category", "P") == "P"]
        best = (pathogenic or other)[0]
        strength = "moderate" if pathogenic else rb.get("pm5", {}).get("lp_strength", "moderate")
        grade = "致病" if pathogenic else "疑似致病"
        stars = int(best.get("stars") or 0)
        return _met("PM5", strength, f"同一位置 p.{ref_aa}{pos} 另有 ClinVar {grade} missense（{best.get('alt_aa')}，{stars}★）", rb)
    return None


def _pm1(row: dict, ctx: Context, rb: dict) -> Evidence | None:
    if not (P.consequences(row.get("CONSEQUENCE")) & P.MISSENSE):
        return None
    gene = P.text(row.get("GENE"))
    spec = gene_spec(ctx, rb, gene)
    parsed = P.hgvs_p(row.get("HGVS_P"))
    if parsed is None:
        return None
    ref_aa, pos, alt = parsed
    label = _vcep_label(spec)
    if spec and not _vcep_allows(spec, "PM1"):
        return Evidence("PM1", "not_met", reason=f"{label} 規格不使用 PM1")
    if spec.get("pm1_other_gene"):
        return Evidence("PM1", "not_met", reason=f"{label} 的 PM1 熱點只定義給同規格的其他基因")
    rules = spec.get("pm1") or ([{"strength": "moderate", "ranges": spec["pm1_regions"]}]
                                if spec.get("pm1_regions") else [])
    if rules:                                     # VCEP hotspots win; outside them no PM1
        rank = {"supporting": 1, "moderate": 2, "strong": 3, "very_strong": 4}
        hits = [(r["strength"], f"p.{a}" if a == b else f"p.{a}–{b}")
                for r in rules for a, b in r.get("ranges") or () if a <= pos <= b]
        hits += [(r["strength"], f"p.{ref_aa}{pos}{alt}，失去或產生 Cys") for r in rules
                 if r.get("residue_change") == "Cys" and "Cys" in (ref_aa, alt) and alt not in ("=", ref_aa)]
        if hits:
            strength, where = max(hits, key=lambda h: rank.get(h[0], 0))
            return _met("PM1", strength, f"位於 {label} 定義的 PM1 熱點／重要區域（{where}）", rb)
        what = "（規格只列失去或產生 Cys 的變異，其他關鍵位置需人工判斷）" if any(
            r.get("residue_change") for r in rules) else ""
        return Evidence("PM1", "not_met", reason=f"不在 {label} 定義的 PM1 熱點／重要區域{what}")
    collagen = ctx.refs.collagen_gly(gene)
    cfg_col = rb.get("pm1_collagen")
    if collagen and cfg_col and ref_aa == "Gly" and alt not in ("=", "Gly") and pos in collagen["positions"]:
        _, length = P.fraction(row.get("PROTEIN_POSITION"))
        if not length or int(length) == int(collagen.get("length") or 0):
            return _met("PM1", cfg_col["strength"],
                        f"膠原蛋白三股螺旋 Gly-X-Y 的甘胺酸被取代（p.Gly{pos}；UniProt {collagen.get('accession')}）", rb)
    note = f"（{label} 的 PM1 熱點表無法自動讀取，改用 ClinVar 推算）" if spec.get("pm1_unparsed") else ""
    cfg = rb.get("pm1_clinvar")
    if not cfg:
        return None
    window = int(cfg["window"])
    entries = ctx.refs.clinvar_missense_window(gene, pos - window, pos + window)
    if entries is None:
        return None
    residues = {e["protein_pos"] for e in entries
                if int(e.get("stars") or 0) >= cfg["min_stars"] and e["protein_pos"] != pos}
    if len(residues) < cfg["supporting_residues"]:
        return None
    benign = [b for b in ctx.refs.benign_missense_window(gene, pos - window, pos + window) or []
              if int(b.get("stars") or 0) >= cfg["benign_min_stars"]]
    where = f"p.{pos} 前後 {window} 個胺基酸內有 {len(residues)} 個位置有 ClinVar ≥{cfg['min_stars']}★ 致病 missense"
    if benign:
        return Evidence("PM1", "not_met", reason=f"{where}，但也有 {len(benign)} 個良性 missense")
    moderate_at = cfg.get("moderate_residues")    # None (v1.2): ClinVar hotspots stay Supporting
    strength = "moderate" if moderate_at and len(residues) >= moderate_at else "supporting"
    return _met("PM1", strength, f"ClinVar 突變熱點：{where}，沒有良性 missense{note}", rb)


def _pp2(row: dict, ctx: Context, rb: dict) -> Evidence | None:
    if not (P.consequences(row.get("CONSEQUENCE")) & P.MISSENSE):
        return None
    cfg = rb.get("pp2")
    gene = P.text(row.get("GENE"))
    counts = ctx.refs.missense_gene_counts(gene) if cfg else None
    if counts is None:
        return None
    plp, blb = counts
    if plp >= cfg["min_plp"] and blb / (plp + blb) <= cfg["max_benign_fraction"]:
        return _met("PP2", "supporting", f"{gene} 的 ClinVar missense 以致病為主（致病 {plp}、良性 {blb}）", rb)
    return None


# ── main entry ─────────────────────────────────────────────────────────────
# ── PS4 (proband counting) ─────────────────────────────────────────────────
def _ps4(row: dict, key: str, ctx: Context, rb: dict, pm2_met: bool) -> tuple[Evidence | None, int | None]:
    """PS4 from reported affected probands instead of PP5 (ClinGen SVI 2018).

    Dominant and X-linked disorders (``ps4.moi``; v1.19 added XL / XLR: a
    hemizygous male has no second allele, so PM3 cannot apply), not autosomal
    recessive ones (PM3), and only when PM2 is met:
    a variant seen in affected people means little if it is also common.
    A: other unrelated patients on this platform whose case marked the
    variant Causative.  B: ClinVar submitters reporting it in affected
    individuals, capped at Supporting.  The stronger of the two counts.
    Returns (evidence or None when PS4 does not apply, in-house count used)."""
    cfg = rb.get("ps4")
    if not cfg:
        return None, None
    if not ctx.moi:
        return Evidence("PS4", "not_evaluated", reason="遺傳模式未知"), None
    codes = P.moi_codes(ctx.moi)
    if not codes & set(cfg.get("moi") or cfg.get("dominant_moi") or ()):
        return Evidence("PS4", "not_met", reason="體染色體隱性疾病以 PM3（與致病變異 trans）評估，不用 PS4"), None
    if cfg.get("requires_pm2", True) and not pm2_met:
        return Evidence("PS4", "not_met", reason="PM2 不成立（族群資料庫中不夠罕見）"), None
    inhouse = ctx.refs.inhouse_probands(key)
    # without a Variation ID ClinVar has no record: {} when the case table is loaded, else None
    clinvar = ctx.refs.clinvar_affected(_variation_id(row))
    rank = {"supporting": 1, "moderate": 2, "strong": 3}
    options, parts = [], []
    if inhouse is None:
        parts.append("院內判讀紀錄未載入")
    elif inhouse:
        strength = next((s for n, s in cfg["inhouse_strength"] if inhouse >= n), None)
        parts.append(f"院內另有 {inhouse} 位無親緣病人判為致病（Causative）")
        if strength:
            options.append(strength)
    else:
        parts.append("院內沒有其他病人判為致病")
    if clinvar is None:
        parts.append("ClinVar 病例資料未載入")
    else:
        text, counted = _ps4_clinvar_text(clinvar, cfg)
        parts.append(text)
        strength = clinvar_ps4_strength(counted, cfg)
        if strength:
            options.append(strength)
    reason = "；".join(parts)
    if options:
        return _met("PS4", max(options, key=lambda x: rank[x]), reason, rb), inhouse
    if inhouse is None and clinvar is None:
        return Evidence("PS4", "not_evaluated", reason=reason), None
    return Evidence("PS4", "not_met", reason=reason), inhouse


def clinvar_ps4_strength(counted: int, cfg: dict) -> str | None:
    """PS4 B strength from the number of ClinVar submitters counted.

    ``clinvar_strength_by_count`` ([[n, strength], …], v10.113, absent = off)
    grades by count (ClinGen-style proband counting with submitters as a proxy
    for probands); otherwise ≥``clinvar_min_submitters`` gives
    ``clinvar_strength`` (Supporting)."""
    table = cfg.get("clinvar_strength_by_count")
    if table:
        return next((s for n, s in sorted(table, key=lambda x: -float(x[0])) if counted >= float(n)), None)
    return cfg["clinvar_strength"] if counted >= cfg["clinvar_min_submitters"] else None


def _ps4_clinvar_cap(cfg: dict) -> str:
    table = cfg.get("clinvar_strength_by_count")
    if table:
        steps = "／".join(f"{int(n) if float(n).is_integer() else n} 個 {STRENGTH_LABEL[s]}"
                         for n, s in sorted(table, key=lambda x: float(x[0])))
        return f"（依提交者數：{steps}）"
    return f"（最多 {STRENGTH_LABEL[cfg['clinvar_strength']]}）"


def _ps4_clinvar_text(clinvar: dict, cfg: dict) -> tuple[str, int]:
    """Reason text and the number of ClinVar submitters counted for PS4 B.

    Affected submissions always count; from case table schema 5 (rule v1.15)
    also P/LP submissions not stating the affected status
    (``clinvar_count_unknown``) and P/LP submissions citing a paper that is
    not a general one (``clinvar_count_cited``, ``general_pmids``)."""
    general = set(cfg.get("general_pmids") or {})
    detail = clinvar.get("detail")
    if detail is None:          # schema ≤4: affected submissions only
        affected, unknown, cited, pmids = clinvar.get("submitters", 0), 0, 0, []
    else:
        affected = unknown = cited = 0
        pmids: list[str] = []
        for d in detail:
            own = [p for p in d.get("pmids") or [] if p not in general]
            kind = d.get("kind")
            if kind == "affected":
                affected += 1
            elif kind == "unknown" and (cfg.get("clinvar_count_unknown") or own):
                unknown += 1
            elif kind in ("unknown", "cited") and cfg.get("clinvar_count_cited") and own:
                cited += 1
            else:
                continue
            pmids += [p for p in own if p not in pmids]
    counted = affected + unknown + cited
    if not counted:
        return "ClinVar 沒有受影響個案、未註明有無症狀或引用文獻的 P/LP 提交", 0
    pieces = []
    if affected:
        m = clinvar.get("individuals") or 0
        pieces.append(f"{affected} 個在受影響個案中報告" + (f"（至少 {m} 位個案）" if m else ""))
    if unknown:
        pieces.append(f"{unknown} 個 P/LP 提交未註明是否有症狀")
    if cited:
        pieces.append(f"{cited} 個 P/LP 提交引用文獻")
    text = f"ClinVar {counted} 個提交者：" + "、".join(pieces)
    if pmids:
        more = f" 等 {len(pmids)} 篇" if len(pmids) > 5 else ""
        text += f"；引用 PMID {', '.join(pmids[:5])}{more}"
    return text + _ps4_clinvar_cap(cfg), counted


def _variation_id(row: dict) -> str:
    variation = P.text(row.get("CLINVAR_VARIATION_ID")) or P.text(row.get("CLINVAR_LATEST_VARIATION_ID"))
    return variation.split(",")[0].strip() if variation else ""


def _pm3(row: dict, ctx: Context, rb: dict, too_common: bool) -> Evidence | None:
    """PM3 from ClinVar submissions describing homozygous / compound-heterozygous patients.

    Recessive (AR) genes only.  ClinGen SVI PM3 points (rule v1.14): a submitter
    group that states the trans phase explicitly with a P/LP partner counts
    ``pm3.trans_points`` (1), any other biallelic report ``pm3.other_points``
    (0.5); submitters quoting a common PMID form one group.  Strength from
    ``pm3.strength_points`` (0.5 Supporting, 1 Moderate, 2 Strong); capped at
    Strong because ClinVar text cannot show the patients are different."""
    cfg = rb.get("pm3")
    if not cfg:
        return None
    if not ctx.moi:
        return Evidence("PM3", "not_evaluated", reason="遺傳模式未知")
    if not P.moi_codes(ctx.moi) & set(cfg["recessive_moi"]):
        return None                                   # dominant-only genes: PM3 does not apply
    if too_common:
        return Evidence("PM3", "not_met", reason="族群頻率過高（BA1／BS1）")
    found = ctx.refs.clinvar_biallelic(_variation_id(row))
    if found is None:
        return Evidence("PM3", "not_evaluated", reason="ClinVar 病例資料未載入（或為舊版，未含同型合子／複合異型合子）")
    n = int(found.get("submitters") or 0)
    if not n:
        return Evidence("PM3", "not_met", reason="ClinVar 沒有提交者描述同型合子或複合異型合子病人")
    groups = max(1, min(n, int(found.get("independent") or n)))
    trans = min(int(found.get("trans") or 0), groups)
    trans_pts, other_pts = float(cfg["trans_points"]), float(cfg["other_points"])
    points = trans * trans_pts + (groups - trans) * other_pts
    strength = next((st for k, st in cfg["strength_points"] if points >= float(k) - 1e-9), None)
    parts = []
    if trans:
        parts.append(f"明確寫與致病／疑似致病變異 in trans {trans} 組（各 {trans_pts:g} 分）")
    if groups - trans:
        kinds = "、".join(x for x, on in (("同型合子", found.get("hom")),
                                         ("複合異型合子", found.get("comphet"))) if on) or "雙等位"
        parts.append(f"其他描述{kinds}病人 {groups - trans} 組（各 {other_pts:g} 分）")
    reason = f"ClinVar：{'；'.join(parts)}，共 {points:g} 分"
    if groups < n:
        reason += f"（{n} 個提交者中引用相同 PMID 者合併，算 {groups} 組）"
    reason += "；ClinGen 0.5 分 Supporting、1 分 Moderate、2 分 Strong，無法確認是否為不同病人，最高 Strong"
    if not trans:
        reason += "；另一個變異的分類與相位請核對"
    detail = sorted(found.get("detail") or [], key=lambda d: not d.get("trans"))
    quotes = "；".join(f"{d.get('scv') or 'SCV'}：「{d.get('snippet')}」" for d in detail[:2])
    if quotes:
        reason += f"；{quotes}"
    if not strength:
        return Evidence("PM3", "not_met", reason=reason)
    return _met("PM3", strength, reason, rb)


def _ps3(row: dict, ctx: Context, rb: dict, pvs1_met: bool, too_common: bool) -> Evidence | None:
    """PS3 from ClinVar submissions whose text reports an abnormal functional study.

    Whether the assay was validated (controls, OddsPath; Brnich 2019) cannot be
    checked from ClinVar text, so the strength is capped at ``ps3.clinvar_strength``
    (Supporting).  Not with PVS1 (the assay usually confirms the predicted loss
    of function) or when BA1/BS1 is met.  BS3 is not evaluated."""
    cfg = rb.get("ps3")
    if not cfg:
        return None
    found = ctx.refs.clinvar_functional(_variation_id(row))
    if found is None:
        return Evidence("PS3", "not_evaluated", reason="ClinVar 病例資料未載入（或為舊版，未含功能研究描述）")
    n = int(found.get("submitters") or 0)
    if not n:
        return Evidence("PS3", "not_met", reason="ClinVar 提交者文字沒有提到這個變異的異常功能研究")
    pmids: list[str] = []
    for d in found.get("detail") or []:
        pmids += [p for p in d.get("pmids") or [] if p not in pmids]
    quotes = "；".join(f"{d.get('scv') or 'SCV'}：「{d.get('snippet')}」" for d in (found.get("detail") or [])[:2])
    reason = (f"ClinVar {n} 個提交者寫到功能研究結果異常"
              + (f"（PMID {'、'.join(pmids[:5])}{' 等' if len(pmids) > 5 else ''}）" if pmids else "")
              + "；實驗是否經過驗證無法確認，請核對原文")
    if quotes:
        reason += f"；{quotes}"
    if too_common:
        return Evidence("PS3", "not_met", reason="族群頻率過高（BA1／BS1）；" + reason)
    if pvs1_met:
        return Evidence("PS3", "not_met", reason="PVS1 成立，功能研究多半只是確認功能喪失，不重複計分；" + reason)
    return _met("PS3", cfg.get("clinvar_strength", "supporting"), reason, rb)


def pm6_points(groups: int, cfg: dict) -> tuple[float, str | None]:
    """(points, strength or None) for ``groups`` independent assumed de novo reports."""
    points = groups * float(cfg["points_per_group"])
    strength = next((st for k, st in sorted(cfg["strength_points"], key=lambda x: -float(x[0]))
                     if points >= float(k) - 1e-9), None)
    return points, strength


def _pm6(row: dict, ctx: Context, rb: dict, too_common: bool, *, pm2_met: bool = True,
         recurrent: str | None = None) -> Evidence | None:
    """PM6 (assumed de novo) from ClinVar submissions reporting this variant de novo.

    Rulebook ``pm6`` (off until validated).  Dominant and X-linked genes
    (``pm6.moi``).  ClinGen SVI de novo points: whether parentage was confirmed
    and how specific the phenotype is cannot be read from ClinVar, so each
    independent submitter group counts as one assumed de novo proband with a
    consistent phenotype (``points_per_group`` 0.5); submitters quoting a common
    PMID / author-year citation form one group.  0.5 Supporting, 1 Moderate,
    2 Strong, at most Strong.  A confirmed de novo in this patient (PS2) is the
    reviewer's call.

    Guards (v10.139): ``requires_pm2`` (as PS4: a pathogenic de novo dominant
    variant is very rare) and ``block_recurrent`` (seen in many of our patients,
    so not a de novo event; the in-house recurrence rule without the ClinVar
    P/LP exemption)."""
    cfg = rb.get("pm6")
    if not cfg or not cfg.get("enabled"):
        return None
    if not ctx.moi:
        return Evidence("PM6", "not_evaluated", reason="遺傳模式未知")
    if not P.moi_codes(ctx.moi) & set(cfg["moi"]):
        return None                                   # recessive-only genes: de novo is not evidence here
    if too_common:
        return Evidence("PM6", "not_met", reason="族群頻率過高（BA1／BS1）")
    if cfg.get("requires_pm2", True) and not pm2_met:
        return Evidence("PM6", "not_met", reason="PM2 不成立（族群資料庫中不夠罕見，de novo 致病變異應極罕見）")
    if cfg.get("block_recurrent", True) and recurrent:
        return Evidence("PM6", "not_met", reason=f"院內重複出現，不像 de novo：{recurrent}")
    found = ctx.refs.clinvar_denovo(_variation_id(row))
    if found is None:
        return Evidence("PM6", "not_evaluated", reason="ClinVar 病例資料未載入（或為舊版，未含 de novo）")
    n = int(found.get("submitters") or 0)
    if not n:
        return Evidence("PM6", "not_met", reason="ClinVar 沒有提交者描述這個變異為 de novo")
    groups = max(1, min(n, int(found.get("independent") or n)))
    points, strength = pm6_points(groups, cfg)
    per = float(cfg["points_per_group"])
    reason = (f"ClinVar {groups} 組提交者描述 de novo（親子關係無法確認，各以推定 de novo {per:g} 分計），"
              f"共 {points:g} 分")
    if groups < n:
        reason += f"（{n} 個提交者中引用相同文獻者合併，算 {groups} 組）"
    reason += ("；ClinGen 0.5 分 Supporting、1 分 Moderate、2 分 Strong，無法確認是否為不同病人，最高 Strong；"
               "本個案經父母檢驗確認的 de novo（PS2）由判讀者評估")
    detail = found.get("detail") or []
    quotes = "；".join(f"{d.get('scv') or 'SCV'}：「{d.get('snippet')}」" for d in detail[:2])
    if quotes:
        reason += f"；{quotes}"
    if not strength:
        return Evidence("PM6", "not_met", reason=reason)
    return _met("PM6", strength, reason, rb)


def _vcep_floor(e: Evidence, spec: dict) -> None:
    """A VCEP that defines only stronger levels of a criterion (PM6 Moderate only):
    a weaker result is not met."""
    allowed = ((spec or {}).get("criteria") or {}).get(e.code)
    if e.status != "met" or not allowed:
        return
    rank = {"supporting": 1, "moderate": 2, "strong": 3, "very_strong": 4, "stand_alone": 5}
    low = min(allowed, key=lambda k: rank.get(k, 9))
    if rank.get(e.strength, 0) < rank.get(low, 0):
        e.reason += f"（{_vcep_label(spec)} 規格 {e.code} 最低 {STRENGTH_LABEL[low]}）"
        e.status, e.points = "not_met", 0


def _rank_points(evidence: list, row: dict, rb: dict, engine_points: int) -> float:
    """Ranking points: the P-KNN PP3/BP4 strength is replaced by the P-KNN LLR itself.

    The LLR is calibrated on the same points scale (±1 Supporting, ±2
    Moderate, ±4 Strong), so 3.442 ranks above 2.1 although both are
    PP3_Moderate.  An indeterminate P-KNN call (−1 < LLR < 1) adds its LLR
    when no other PP3/BP4 counted and PVS1 is not met.  Classification is
    unchanged."""
    llr = P.first_number(row.get("PKNN_LLR"))
    if llr is None or not (P.consequences(row.get("CONSEQUENCE")) & P.MISSENSE):
        return float(engine_points)
    pknn = [e for e in evidence if e.code in ("PP3", "BP4") and e.reason.startswith("missense：P-KNN")]
    met = [e for e in pknn if e.status == "met"]
    if met:
        return float(engine_points - met[0].points + llr)
    indeterminate = any(e.code == "PP3" and e.status == "not_met" and e.reason.startswith("P-KNN 不確定")
                        for e in evidence)
    others = any(e.status == "met" and e.code in ("PP3", "BP4", "PVS1") for e in evidence)
    if indeterminate and not others:
        return float(engine_points + llr)
    return float(engine_points)


def _clamp(value, low, high):
    if low is not None:
        value = max(value, low)
    if high is not None:
        value = min(value, high)
    return value


def clinvar_eligible(clinvar: dict, rb: dict) -> str | None:
    """What a ClinVar call could do to the points: "adopt" (≥ adopt_min_stars, any
    of the five classes), "floor" (P/LP ≥ floor_min_stars) or None (conflicting, too
    few stars, no class)."""
    category = clinvar.get("category")
    if category not in CLASS_RANGES or clinvar.get("conflict"):
        return None
    stars = int(clinvar.get("stars") or 0)
    if stars >= rb["clinvar"]["adopt_min_stars"]:
        return "adopt"
    if category in ("P", "LP") and stars >= rb["clinvar"]["floor_min_stars"]:
        return "floor"
    return None


def clinvar_adjust(value, rule: dict, mode: str, rb: dict):
    """``value`` (points or ranking points) with the stored ClinVar call applied
    under ``mode``: "own" leaves it, "floor" raises a P/LP ≥2★ variant to
    ``clinvar.floor_points`` (one-way), "adopt" clamps it into the ClinVar class
    (rule ≤ v1.12).  Values already adopted from a VCEP or overridden by BA1 are
    left alone, so validation can re-rank stored results under each mode."""
    rule = rule or {}
    if mode == "own" or rule.get("action") == "overridden" or rule.get("source") == "ClinGen VCEP":
        return value
    eligible = rule.get("eligible")
    if eligible is None and "eligible" not in rule:     # results stored before v1.13
        eligible = clinvar_eligible(rule, rb)
    category = rule.get("category")
    if not eligible or category not in CLASS_RANGES:
        return value
    if mode == "adopt" and eligible == "adopt":
        _name, low, high = CLASS_RANGES[category]
        return _clamp(value, low, high)
    if category in ("P", "LP") and int(rule.get("stars") or 0) >= rb["clinvar"]["floor_min_stars"]:
        return max(value, type(value)(rb["clinvar"]["floor_points"]))
    return value


def evaluate_variant(rows, context: Context | None = None, rulebook: dict | None = None) -> dict:
    rows = [rows] if isinstance(rows, dict) else list(rows)
    if not rows:
        raise ValueError("evaluate_variant needs at least one row")
    ctx = context or Context()
    rb = rulebook or load_rulebook()
    row = _primary_row(rows)
    key = P.variant_key(row)
    clinvar = _clinvar(row, ctx)
    expert = P.clinvar_category(row.get("CLINGEN_VCEP_CLASS"))
    expert = None if expert == "CONFLICT" else expert
    freq, pm2_freq = frequency_pair(row, rb)
    flags: list[dict] = []
    protected = _plp_supported(clinvar, expert)
    # ClinVar P/LP above the BA1 level is trusted only on the ClinGen BA1 exception
    # list or from a VCEP; otherwise BA1 applies and ClinVar is not adopted (rule v1.12)
    clinvar_overridden = False
    override_af = rb["clinvar"].get("override_max_af")
    if (override_af is not None and expert is None and freq["max_af"] is not None
            and freq["max_af"] > override_af and clinvar.get("category") in ("P", "LP")
            and not ctx.refs.ba1_exception(key)):
        protected, clinvar_overridden = False, True
        flags.append({"code": "clinvar_overridden",
                      "message": f"ClinVar {clinvar.get('category')}（{int(clinvar.get('stars') or 0)}★）但最大 AF "
                                 f"{_fmt_af(freq['max_af'])} > {override_af}，且不在 ClinGen BA1 例外清單："
                                 "不採用 ClinVar，依頻率判讀"})
    recurrent, recurrence_note = _recurrence(row, key, ctx, rb, freq, protected)
    if recurrent:
        flags.append({"code": "recurrent", "message": recurrent})
    evidence: list[Evidence] = []

    # frequency: BA1 / BS1 / PM2
    cfg = rb["frequency"]
    max_af = freq["max_af"]
    ad_like = _ad_like(ctx, rb)
    recessive = _recessive_only(ctx)
    exempt = protected or ctx.refs.ba1_exception(key)
    gene = P.text(row.get("GENE"))
    spec = gene_spec(ctx, rb, gene)
    vlabel = _vcep_label(spec)
    if spec:
        flags.append({"code": "vcep", "message": f"套用 {vlabel} 規格（{spec.get('url') or ''}）"})
    ba1 = bs1 = False
    ba1_threshold = _vcep_threshold(spec, "ba1", ad_like, recessive)
    ba1_from = f"（{vlabel}）" if ba1_threshold is not None else ""
    ba1_threshold = cfg["ba1"] if ba1_threshold is None else ba1_threshold
    if max_af is not None and max_af > ba1_threshold and _vcep_allows(spec, "BA1"):
        if exempt:
            evidence.append(Evidence("BA1", "not_met", reason=f"最大 AF {_af_text(max_af, freq)} > {ba1_threshold}{ba1_from}，但為已知致病變異或例外清單"))
            flags.append({"code": "frequency_conflict", "message": "族群頻率高但 ClinVar ≥2★ 致病或列於例外清單"})
        else:
            evidence.append(_met("BA1", "stand_alone", f"最大 AF {_af_text(max_af, freq)} > {ba1_threshold}{ba1_from}", rb))
            ba1 = True
    limits = frequency_limits(ctx, rb, gene, key, spec, row)
    bs1_threshold, bs1_from = limits["bs1"], limits["bs1_from"]
    bs1_gene = limits["bs1_source"] == "gene"
    bs1_text = _fmt_af(bs1_threshold) if bs1_gene else bs1_threshold
    if not ba1 and max_af is not None and max_af > bs1_threshold and _vcep_allows(spec, "BS1"):
        if exempt:
            evidence.append(Evidence("BS1", "not_met", reason=f"最大 AF {_af_text(max_af, freq)} > {bs1_text}，但為已知致病變異或例外清單"))
        else:
            mode = (_gene_af_text(gene, limits["gene_limit"]) if bs1_gene
                    else "顯性／X 性聯" if ad_like else ("遺傳模式未知" if ad_like is None else "隱性或混合"))
            evidence.append(_met("BS1", "strong", f"最大 AF {_af_text(max_af, freq)} > {bs1_text}（{mode}）{bs1_from}", rb))
            bs1 = True
    elif (bs1_gene and not ba1 and max_af is not None and max_af > limits["bs1_default"]
          and _vcep_allows(spec, "BS1")):
        # the default threshold would have given BS1: say why the gene's own threshold did not
        evidence.append(Evidence("BS1", "not_met", reason=f"最大 AF {_af_text(max_af, freq)} ≤ {bs1_text}"
                                                          f"（{_gene_af_text(gene, limits['gene_limit'])}）"))
    if ba1 or bs1:
        evidence.append(Evidence("PM2", "not_met", reason="族群頻率過高"))
    elif recurrent:
        evidence.append(Evidence("PM2", "not_met", reason="院內重複出現"))
    elif not _vcep_allows(spec, "PM2"):
        evidence.append(Evidence("PM2", "not_met", reason=f"{vlabel} 規格不使用 PM2"))
    else:
        limit, pm2_from = limits["pm2"], limits["pm2_from"]
        vcep_limit = limits["pm2_source"] == "vcep"
        pm2_gene = limits["pm2_source"] == "gene"
        xlr = limits["xlr"]
        pm2cfg = rb.get("pm2") or {}
        p_af = pm2_freq["max_af"]                     # same as BA1 / BS1 unless fallback_scope is "pm2"
        if not p_af:                                # missing or 0 in every large population database
            evidence.append(_met("PM2", pm2cfg.get("absent_strength", "supporting"),
                                 "未在族群資料庫出現", rb))
        elif p_af <= limit:
            # an expert-panel threshold: its own strength applies (_apply_vcep caps to the spec)
            low = (pm2cfg.get("absent_strength") if vcep_limit
                   else pm2cfg.get("recessive_low_strength") if xlr or (recessive and not ad_like) else None)
            strength = low or pm2cfg.get("rare_strength", "supporting")
            note = (("，X 性聯隱性頻率極低（ACMG 2015 原文）" if xlr
                     else "，隱性遺傳頻率極低（ACMG 2015 原文）") if low and not vcep_limit and not pm2_gene else "")
            shown = _fmt_af(limit) if pm2_gene or limits["pm2_source"] == "imprinted" else limit
            evidence.append(_met("PM2", strength, f"最大 AF {_af_text(p_af, pm2_freq)} ≤ {shown}{pm2_from}{note}", rb))
        elif limits.get("pm2_supporting") and p_af <= limits["pm2_supporting"]:
            shown = _fmt_af(limit) if pm2_gene or limits["pm2_source"] == "imprinted" else limit
            evidence.append(_met("PM2", pm2cfg.get("rare_strength", "supporting"),
                                 f"最大 AF {_af_text(p_af, pm2_freq)} > {shown}{pm2_from}，"
                                 f"≤ {_fmt_af(limits['pm2_supporting'])}{limits['pm2_supporting_from']}", rb))
        else:
            shown = _fmt_af(limit) if pm2_gene or limits["pm2_source"] == "imprinted" else limit
            evidence.append(Evidence("PM2", "not_met", reason=f"最大 AF {_af_text(p_af, pm2_freq)} > {shown}{pm2_from}"))

    # variant effect
    pvs1, splice_fallback = _pvs1(rows, row, ctx, rb, recurrent)
    if pvs1 is not None:
        evidence.append(pvs1)
    pvs1_met = pvs1 is not None and pvs1.status == "met"
    splice, splice_tool = _splice_score(row)
    for item in (_missense(row, rb, splice, splice_tool),
                 _splicing(row, rb, splice, splice_tool, splice_fallback),
                 _bp7(row, rb, splice, splice_tool),
                 _inframe(row, rb),
                 _same_residue(row, ctx, key, rb),
                 _pm1(row, ctx, rb),
                 _pp2(row, ctx, rb)):
        if item is not None:
            evidence.append(item)

    _apply_vcep(evidence, spec, rb)
    _pm2_with_pvs1(evidence, rb)

    pm2_met = any(e.code == "PM2" and e.status == "met" for e in evidence)
    ps4, ps4_inhouse = _ps4(row, key, ctx, rb, pm2_met)
    if ps4 is not None:
        _apply_vcep([ps4], spec, rb)
        evidence.append(ps4)
    pm3 = _pm3(row, ctx, rb, ba1 or bs1)
    if pm3 is not None:
        _apply_vcep([pm3], spec, rb)
        evidence.append(pm3)
        if ps4 is not None and ps4.status == "met" and pm3.status == "met":
            weaker = min((ps4, pm3), key=lambda e: (e.points, e.code == "PS4"))
            weaker.reason += "（PS4 與 PM3 可能描述同一批病人，只計較強者）"
            weaker.status, weaker.points = "not_met", 0
    ps3 = _ps3(row, ctx, rb, pvs1_met, ba1 or bs1)
    if ps3 is not None:
        _apply_vcep([ps3], spec, rb)
        evidence.append(ps3)
    pm6_recurrent = recurrent or (_recurrence(row, key, ctx, rb, freq, False)[0] if protected else None)
    pm6 = _pm6(row, ctx, rb, ba1 or bs1, pm2_met=pm2_met, recurrent=pm6_recurrent)
    if pm6 is not None:
        _apply_vcep([pm6], spec, rb)
        _vcep_floor(pm6, spec)
        evidence.append(pm6)
        if (rb["pm6"].get("exclusive_with_ps4") and ps4 is not None
                and ps4.status == "met" and pm6.status == "met"):
            weaker = min((ps4, pm6), key=lambda e: (e.points, e.code != "PM6"))
            weaker.reason += "（PS4 與 PM6 可能來自同一批 ClinVar 提交者，只計較強者）"
            weaker.status, weaker.points = "not_met", 0

    # double counting
    met = [e for e in evidence if e.status == "met"]
    if pvs1_met:
        for e in met:
            if e.code in ("PP3", "PM4"):
                e.status, e.reason = "not_met", e.reason + "（PVS1 成立，不重複計分）"
                e.points = 0
    for code in ("PP3", "BP4"):
        same = [e for e in evidence if e.status == "met" and e.code == code]
        if len(same) > 1:
            keep = max(same, key=lambda e: abs(e.points))
            for e in same:
                if e is not keep:
                    e.status, e.reason, e.points = "not_met", e.reason + f"（{code} 只計一次）", 0
    if any(e.status == "met" and e.code == "BP7" for e in evidence):
        for e in evidence:
            if e.status == "met" and e.code == "BP4" and e.reason.startswith("剪接"):
                e.status, e.reason, e.points = "not_met", e.reason + "（已給 BP7）", 0
    pp3 = next((e for e in evidence if e.status == "met" and e.code == "PP3"), None)
    pm1 = next((e for e in evidence if e.status == "met" and e.code == "PM1"), None)
    if pp3 and pm1 and pp3.points + pm1.points > rb["pm1_pp3_cap"]:
        pm1.status, pm1.reason, pm1.points = "not_met", pm1.reason + "（PM1 + PP3 合計上限 4 點）", 0

    met = [e for e in evidence if e.status == "met"]
    engine_points = sum(e.points for e in met)
    engine_class = "Benign" if ba1 else _class_for(engine_points)
    rank = _rank_points(evidence, row, rb, engine_points)
    if ba1:                                  # stand-alone benign ranks as Benign, not as the point sum (v1.12)
        rank = min(rank, float(CLASS_RANGES["B"][2]))

    # ClinVar never adds points.  A ClinGen VCEP call is adopted (shown and ranked);
    # a ClinVar ≥2★ call moves points/ranking only under ``clinvar.rank_mode``
    # "floor" / "adopt" — the default "own" keeps the rule's own call (rule v1.13)
    mode = rb["clinvar"].get("rank_mode", "adopt")
    action = {"action": "none", "source": clinvar.get("source"),
              "category": clinvar.get("category"), "stars": clinvar.get("stars"),
              "conflict": bool(clinvar.get("conflict")), "mode": mode,
              "eligible": None if clinvar_overridden else clinvar_eligible(clinvar, rb)}
    points, classification = engine_points, engine_class
    if clinvar_overridden:
        action["action"] = "overridden"
    elif expert in CLASS_RANGES:
        action.update(source="ClinGen VCEP", category=expert, action="adopt", conflict=False)
        name, low, high = CLASS_RANGES[expert]
        points, rank = _clamp(points, low, high), _clamp(rank, low, high)
        classification = name
    elif action["eligible"] and mode != "own":
        adjusted = clinvar_adjust(points, action, mode, rb)
        rank = clinvar_adjust(rank, action, mode, rb)
        if mode == "adopt" and action["eligible"] == "adopt":
            action["action"], classification = "adopt", CLASS_RANGES[clinvar["category"]][0]
        elif adjusted != points:
            action["action"], classification = "floor", _class_for(int(adjusted))
        points = adjusted

    criteria = {e.code: {"enabled": True, "strength": e.strength} for e in met}
    text = ",".join(_token(code, criteria[code]["strength"]) for code in CRITERIA_ORDER if code in criteria)
    not_evaluated = [{"code": e.code, "reason": e.reason} for e in evidence if e.status == "not_evaluated"]
    if recurrence_note:
        not_evaluated.append({"code": "RECURRENCE", "reason": recurrence_note})
    return {
        "version": rb["version"],
        "variant_key": key,
        "gene": P.text(row.get("GENE")),
        "transcript": P.text(row.get("TRANSCRIPT")),
        "transcript_type": P.text(row.get("TRANSCRIPT_TYPE")),
        "points": int(points),
        "classification": classification,
        "engine_points": int(engine_points),
        "engine_classification": engine_class,
        "criteria": criteria,
        "criteria_text": text,
        "evidence": [e.as_dict() for e in evidence],
        "not_evaluated": not_evaluated,
        "flags": flags,
        "clinvar_rule": action,
        "vcep": ({"svi": spec.get("svi"), "version": spec.get("version"), "vcep": spec.get("vcep"),
                  "url": spec.get("url")} if spec else None),
        "ps4_inhouse": ps4_inhouse,
        "rank_points": round(rank, 3),
        "frequency": dict({"max_af": max_af, "gnomad_max": freq["gnomad_max"],
                           "inhouse_af": freq["inhouse_af"], "inhouse_used": freq["inhouse_used"]},
                          **({"pm2_max_af": pm2_freq["max_af"]} if pm2_freq is not freq else {})),
    }
