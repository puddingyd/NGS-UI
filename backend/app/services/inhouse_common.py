"""院內常見 (in-house common) SNVs: marking, hiding and a ranking penalty.

Two in-house sources say a variant is common in our own population:

* the WES recurrence table (``acmg_engine.recurrence``): the fraction of WES
  patients carrying the variant, counted only for WES cases and only once the
  table holds ``WES_MIN_PATIENTS`` patients (the case's own patient is left
  out of both counts);
* the in-house WGS AF (``INHOUSE_AF/AN``, about 1,400 genomes), available for
  every case;

plus the administrators' manual lists (``inhouse_common_lists``, kept
separately for WES and WGS cases): 院內常見清單 (level 2 whatever the
frequencies say) and 真實致病變異清單 (never penalised).

Display: the main screen hides a variant (unless rescued; see ``app.js``) when
``AF_NCKUH ≥ 0.02 & AC ≥ 50``, when ≥ 2 % of WES patients carry it, or when
it is on 院內常見清單.  Ranking: the points used for ``total_score`` drop by
4 (level 1) or 8 (level 2); the ACMG class and the tier are not changed.

    WES patients carrying   ≥ 2 % → 4 points   ≥ 5 % → 8 points
    in-house WGS AF         ≥ 2 % → 4 points   ≥ 5 % → 8 points   (AN ≥ 2000)

The higher of the two levels is used.  BS1/BA1 already in the effective ACMG
points count towards the target (``extra = max(0, target − BS1 4 / BA1 8
deduction)``), because the in-house AF is part of the max AF used for
BS1/BA1.

No penalty when the gnomAD East Asian AF explains the in-house frequency:
in-house AF < ``EAS_EXPLAIN_RATIO`` (3) × max(gnomAD genome EAS, exome EAS AF),
the in-house AF being the WGS AF or, for WES carriers, 1 − √(1 − fraction)
(Hardy-Weinberg), whichever is higher.  Also no penalty for the ClinGen BA1
exception list and for 真實致病變異清單, and none (and not hidden) when a
reviewer marked the same variant Causative (status 1) in another case
(``manual_acmg`` observations; 2 / C do not count), as for CNV.  Variants on
院內常見清單 are always penalised and hidden; only this case's own 1/2/C
brings them back.

History: 2026-12-05 level 1 lowered to 2 %; 2026-12-17 (v10.145, user
decision) WES level 2 lowered from 10 % to 5 %, and the blanket ClinVar ≥2★
P/LP exemption replaced by the gnomAD EAS rule (many ClinVar P/LP variants
common in our WES are artefacts; true common pathogenic variants such as
GJB2 c.109G>A are explained by gnomAD EAS, Taiwanese frequencies being at most
about twice the East Asian ones); 2026-12-17 (v10.146) the manual lists
split into WES and WGS, 不扣分清單 renamed 真實致病變異清單; v10.147 a variant
marked Causative in another case is neither hidden nor penalised.  (The rule
engine's own recurrence guard for PVS1 / PM2 / PM6, ``rulebook recurrence``,
is separate and unchanged.)
"""
from __future__ import annotations

import math
import re

from . import inhouse_common_lists

WES_MIN_PATIENTS = 100
WES_LEVELS = ((0.05, 2), (0.02, 1))
WGS_LEVELS = ((0.05, 2), (0.02, 1))
WGS_MIN_AN = 2000
LEVEL_POINTS = {0: 0, 1: 4, 2: 8}
HIDE_WES_FRACTION = 0.02
EAS_EXPLAIN_RATIO = 3.0
_EAS_KEYS = ("AF_eas", "AF_exome_eas")

_SNV_ID = re.compile(r"^(?:chr)?[0-9XYxy]{1,2}-\d+-[ACGTNacgtn]+-[ACGTNacgtn]+$")


def _num(value):
    try:
        out = float(value)
    except (TypeError, ValueError):
        return None
    return out if out == out else None


def _recurrence_key(variant_id: str) -> str:
    return variant_id if variant_id.lower().startswith("chr") else "chr" + variant_id


def _level(value, levels) -> int:
    if value is None:
        return 0
    for threshold, level in levels:
        if value >= threshold:
            return level
    return 0


def _wes_counts(variants: dict, sample_id: str, mrn: str) -> dict[str, tuple[int, int]]:
    try:
        from .acmg_engine import runner
        store = runner.shared_recurrence()
        if store is None:
            return {}
        patient = runner.case_patient(store, sample_id, mrn)
        keys = {vid: _recurrence_key(vid) for vid in variants if _SNV_ID.match(str(vid))}
        counts = store.lookup_many(set(keys.values()), exclude_patient=patient or None)
        total = store.patient_count() - (1 if patient and store.has_patient(patient) else 0)
    except Exception as exc:  # noqa: BLE001 — marking never blocks loading
        print(f"[inhouse-common] WES recurrence unavailable sample={sample_id}: {type(exc).__name__}: {exc}",
              flush=True)
        return {}
    if total < WES_MIN_PATIENTS:
        return {}
    return {vid: (counts.get(key, 0), total) for vid, key in keys.items()}


def carrier_af(fraction) -> float | None:
    """Allele frequency from a carrier fraction (Hardy-Weinberg)."""
    if fraction is None:
        return None
    fraction = min(max(float(fraction), 0.0), 1.0)
    return 1.0 - math.sqrt(1.0 - fraction)


def eas_af(variant: dict) -> float | None:
    values = [a for a in (_num(variant.get(k)) for k in _EAS_KEYS) if a is not None]
    return max(values) if values else None


def explained_by_eas(inhouse_af, eas, ratio: float = EAS_EXPLAIN_RATIO) -> bool:
    return bool(inhouse_af is not None and eas is not None and eas > 0 and inhouse_af < ratio * eas)


def _list_lookup(seq: str):
    try:
        return inhouse_common_lists.lists_for(seq)
    except Exception as exc:  # noqa: BLE001
        print(f"[inhouse-common] manual lists unavailable: {type(exc).__name__}: {exc}", flush=True)
        return {}, {}


MARKED_LIST_LIMIT = 10


def _marked_elsewhere(variant_ids, *, sample_id: str, genome_build: str) -> dict[str, list[str]]:
    """Variant → other samples marking it Causative (status 1)."""
    if not variant_ids:
        return {}
    try:
        from . import manual_acmg
        return manual_acmg.bulk_marked_samples(genome_build or "hg38", variant_ids, status="1",
                                               exclude_sample_id=sample_id)
    except Exception as exc:  # noqa: BLE001 — marking never blocks loading
        print(f"[inhouse-common] marked lookup failed sample={sample_id}: {type(exc).__name__}: {exc}",
              flush=True)
        return {}


def annotate(variants: dict, *, sample_id: str, test_type: str, mrn: str = "",
             genome_build: str = "hg38") -> None:
    """Add ``wes_recurrence`` (WES cases), ``inhouse_common`` (level / basis) and
    ``inhouse_common_list`` (the manual list a variant is on for this case's
    assay: WES, or WGS for WGS / TITAN-WGS)."""
    if not variants:
        return
    seq = inhouse_common_lists.seq_for(test_type)
    wes = _wes_counts(variants, sample_id, mrn) if seq == "wes" else {}
    common_list, keep_list = _list_lookup(seq)
    for vid, variant in variants.items():
        if not isinstance(variant, dict):
            continue
        variant.pop("wes_recurrence", None)
        variant.pop("inhouse_common", None)
        variant.pop("inhouse_common_list", None)
        listed, entry = None, None
        if common_list or keep_list:
            try:
                key = inhouse_common_lists.normalize_key(vid)
            except ValueError:
                key = None
            if key and key in common_list:
                listed, entry = "common", common_list[key]
            elif key and key in keep_list:
                listed, entry = "keep", keep_list[key]
        if listed:
            variant["inhouse_common_list"] = listed
        basis = []
        level = 0
        estimates = []
        fraction = None
        hit = wes.get(vid)
        if hit:
            count, total = hit
            fraction = count / total if total else 0.0
            variant["wes_recurrence"] = {"count": count, "patients": total, "fraction": round(fraction, 4)}
            wes_level = _level(fraction, WES_LEVELS)
            if wes_level:
                basis.append(f"院內 WES {count}/{total} 位病人（{fraction:.1%}）")
                level = max(level, wes_level)
            estimates.append(carrier_af(fraction))
        af, an = _num(variant.get("inhouse_af")), _num(variant.get("inhouse_an"))
        if af is not None and an is not None and an >= WGS_MIN_AN:
            wgs_level = _level(af, WGS_LEVELS)
            if wgs_level:
                basis.append(f"院內 WGS AF {af:.3g}（AN {int(an)}）")
                level = max(level, wgs_level)
            estimates.append(af)
        if listed == "common":
            note = str((entry or {}).get("note") or "").strip()
            basis.insert(0, f"手動院內常見清單（{seq.upper()}）" + (f"：{note}" if note else ""))
            level = 2
        if not level:
            continue
        inhouse_af = max(estimates) if estimates else None
        eas = eas_af(variant)
        variant["inhouse_common"] = {
            "level": level, "target": LEVEL_POINTS[level], "basis": "；".join(basis),
            "hide_wes": bool(fraction is not None and fraction >= HIDE_WES_FRACTION),
            "manual": listed == "common", "keep": listed == "keep", "seq": seq,
            "inhouse_af": None if inhouse_af is None else round(inhouse_af, 6),
            "eas_af": eas,
            "explained": explained_by_eas(inhouse_af, eas),
        }
    common = [vid for vid, v in variants.items() if isinstance(v, dict) and v.get("inhouse_common")]
    marked = _marked_elsewhere(common, sample_id=sample_id, genome_build=genome_build)
    if not marked:
        return
    from . import manual_acmg
    for vid in common:
        try:
            samples = marked.get(manual_acmg.normalize_variant_id(vid))
        except ValueError:
            continue
        if samples:
            info = variants[vid]["inhouse_common"]
            info["marked_count"] = len(samples)
            info["marked"] = samples[:MARKED_LIST_LIMIT]


def frequency_deduction(criteria_text) -> int:
    """Points BA1/BS1 already take off the effective ACMG score."""
    from . import manual_acmg
    parsed, _unknown = manual_acmg.parse_criteria_text(criteria_text)
    out = 0
    for code in ("BA1", "BS1"):
        evidence = parsed.get(code)
        if evidence:
            out = max(out, manual_acmg._POINTS.get(evidence.get("strength"), 0))
    return out


_BA1_EXCEPTIONS: set | None = None


def _ba1_exception(variant: dict) -> bool:
    global _BA1_EXCEPTIONS
    if _BA1_EXCEPTIONS is None:
        try:
            from .acmg_engine.ref_store import load_ba1_exceptions
            _BA1_EXCEPTIONS = load_ba1_exceptions()
        except Exception:  # noqa: BLE001
            _BA1_EXCEPTIONS = set()
    return str(variant.get("id") or "") in _BA1_EXCEPTIONS


def exemption(variant: dict, info: dict) -> str:
    """Why a 院內常見 variant keeps its ranking points ('' = penalised)."""
    if info.get("keep"):
        return "真實致病變異清單"
    if info.get("manual"):
        return ""
    if info.get("marked_count"):
        return f"其他個案標為 Causative（{info['marked_count']} 例）"
    if info.get("explained"):
        return (f"gnomAD 東亞 AF {info.get('eas_af'):.3g} 可解釋院內頻率 {info.get('inhouse_af'):.3g}"
                f"（低於 {EAS_EXPLAIN_RATIO:g} 倍）")
    if _ba1_exception(variant):
        return "ClinGen BA1 例外清單"
    return ""


def apply_penalty(variant: dict, *, scope: str, score, criteria_text) -> float | None:
    """Ranking points after the penalty; records ``inhouse_common.penalty`` / ``exempt``."""
    info = variant.get("inhouse_common")
    points = _num(score)
    if not isinstance(info, dict):
        return points
    info.pop("exempt", None)
    info["penalty"] = 0
    if scope in ("sample", "global"):
        info["exempt"] = "判讀者已手動判讀 ACMG"
        return points
    reason = exemption(variant, info)
    if reason:
        info["exempt"] = reason
        return points
    already = frequency_deduction(criteria_text)
    extra = max(0, int(info.get("target") or 0) - already)
    info["already"] = already
    info["penalty"] = extra
    if not extra:
        return points
    return (points or 0.0) - extra
