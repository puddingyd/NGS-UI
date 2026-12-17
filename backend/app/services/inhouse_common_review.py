"""Read-only review of 院內常見 variants and the gnomAD EAS exemption (v10.145).

Lists every variant that the in-house frequencies make 院內常見 for the whole
cohort (WES carriers ≥ 2 % of WES patients, or in-house WGS AF ≥ 2 % with
AN ≥ 2000, or on the manual 院內常見清單), and for each one whether the
ranking penalty applies under

* the old rule (v10.144: WES level 2 at 10 %, ClinVar ≥2★ P/LP exempt unless
  gnomAD > 5 %, BA1 exception list exempt);
* the new rule with ``ratio`` 2 and 3 (exempt when in-house AF < ratio ×
  gnomAD East Asian AF, BA1 exception list, 真實致病變異清單; 院內常見清單 never
  exempt).

Annotations (gene, HGVS, gnomAD, ClinVar) come from the cases' review TSVs, so
variants filtered out of every review TSV (e.g. gnomAD genome AF ≥ 1 %) are
listed without them.  The WES fraction is the whole cohort (a case's own
patient is not left out as on the cards).  Output has no sample IDs.
"""
from __future__ import annotations

import csv
import gzip
import json
import shutil
import sqlite3
import subprocess
import sys
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from . import inhouse_common as IC
from . import inhouse_common_lists as LISTS

OLD_WES_LEVELS = ((0.10, 2), (0.02, 1))
OLD_CLINVAR_MAX_AF = 0.05
RATIOS = (2.0, 3.0)
_PLP = {"pathogenic", "likely pathogenic", "pathogenic/likely pathogenic", "likely pathogenic/pathogenic"}
_POP = ("GNOMAD_G_AF", "GNOMAD_G_EAS_AF", "GNOMAD_E_AF", "GNOMAD_E_EAS_AF")
csv.field_size_limit(sys.maxsize)


def _num(value):
    try:
        out = float(value)
    except (TypeError, ValueError):
        return None
    return out if out == out else None


def _text(value) -> str:
    return "" if value in (None, ".", "NA", "-") else str(value)


def _key(value) -> str | None:
    try:
        return LISTS.normalize_key(value)
    except ValueError:
        return None


# ── in-house sources ────────────────────────────────────────────────────────
def wes_candidates(db: Path, min_fraction: float = 0.02) -> tuple[dict[str, int], int]:
    """{normalised key: patients} with ≥ min_fraction of WES patients, and the patient total."""
    if not Path(db).is_file():
        return {}, 0
    conn = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
    try:
        total = conn.execute("SELECT COUNT(DISTINCT patient_key) FROM samples").fetchone()[0] or 0
        if not total:
            return {}, 0
        ready = conn.execute("SELECT value FROM meta WHERE key='variant_patients'").fetchone()
        if ready and ready[0] == "ready":
            rows = conn.execute("SELECT variant_key, patients FROM variant_patients WHERE patients >= ?",
                                (min_fraction * total,))
        else:
            rows = conn.execute(
                "SELECT v.variant_key, COUNT(DISTINCT s.patient_key) AS n FROM sample_variants v "
                "JOIN samples s ON s.sample_id = v.sample_id GROUP BY v.variant_key HAVING n >= ?",
                (min_fraction * total,))
        out: dict[str, int] = {}
        for key, patients in rows:
            nk = _key(key)
            if nk:
                out[nk] = max(out.get(nk, 0), int(patients))
        return out, int(total)
    finally:
        conn.close()


def _info(field: str) -> dict:
    out = {}
    for item in field.split(";"):
        name, _, value = item.partition("=")
        out[name] = value
    return out


def wgs_candidates(vcf: Path, min_af: float = 0.02, min_an: int = IC.WGS_MIN_AN) -> dict[str, tuple]:
    """{normalised key: (AF, AN, AC)} from the in-house AF VCF (bcftools when available)."""
    if not Path(vcf).is_file():
        return {}
    bcftools = shutil.which("bcftools")
    if bcftools:
        proc = subprocess.Popen(
            [bcftools, "view", "-H", "-i", f"INFO/INHOUSE_AF>={min_af} && INFO/INHOUSE_AN>={min_an}", str(vcf)],
            stdout=subprocess.PIPE, text=True)
        lines = proc.stdout
    else:
        proc = None
        lines = (line for line in gzip.open(vcf, "rt") if not line.startswith("#") and "INHOUSE_AF=" in line)
    out: dict[str, tuple] = {}
    try:
        for line in lines:
            cols = line.rstrip("\n").split("\t", 8)
            if len(cols) < 8:
                continue
            info = _info(cols[7])
            for i, alt in enumerate(cols[4].split(",")):
                afs, acs = info.get("INHOUSE_AF", "").split(","), info.get("INHOUSE_AC", "").split(",")
                af = _num(afs[i] if i < len(afs) else None)
                an = _num(info.get("INHOUSE_AN"))
                if af is None or an is None or af < min_af or an < min_an:
                    continue
                key = _key(f"{cols[0]}-{cols[1]}-{cols[3]}-{alt}")
                if key:
                    ac = _num(acs[i] if i < len(acs) else None)
                    out[key] = (af, an, ac)
    finally:
        if proc is not None:
            proc.stdout.close()
            proc.wait()
    return out


def marked_counts(db: Path) -> dict[str, Counter]:
    """{normalised key: Counter(status)} from the reviewer observations (status 1 / 2)."""
    out: dict[str, Counter] = {}
    if not Path(db).is_file():
        return out
    conn = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
    try:
        for variant_id, status, n in conn.execute(
                "SELECT variant_id, status, COUNT(*) FROM observations WHERE genome_build='hg38' "
                "GROUP BY variant_id, status"):
            key = _key(variant_id)
            if key:
                out.setdefault(key, Counter())[str(status)] += int(n)
    except sqlite3.Error:
        pass
    finally:
        conn.close()
    return out


def scan_reviews(paths, wanted: set[str], workers: int = 8) -> dict[str, dict]:
    """First review-TSV row (annotations) and the number of cases for each wanted key."""
    found: dict[str, dict] = {}
    cases: Counter = Counter()

    def one(path: Path) -> dict[str, dict]:
        rows: dict[str, dict] = {}
        try:
            with open(path, newline="", encoding="utf-8", errors="replace") as handle:
                for row in csv.DictReader(handle, delimiter="\t"):
                    key = _key(f"{row.get('CHROM')}-{row.get('POS')}-{row.get('REF')}-{row.get('ALT')}")
                    if key in wanted and key not in rows:
                        rows[key] = row
        except OSError:
            pass
        return rows

    with ThreadPoolExecutor(max_workers=max(1, workers)) as pool:
        for rows in pool.map(one, list(paths)):
            for key, row in rows.items():
                cases[key] += 1
                found.setdefault(key, row)
    return {key: {"row": row, "cases": cases[key]} for key, row in found.items()}


# ── decisions ───────────────────────────────────────────────────────────────
def _clinvar(row: dict) -> tuple[str, float | None]:
    sig = row.get("CLINVAR_BASE_SIG") or row.get("CLINVAR_SIG") or ""
    stars = row.get("CLINVAR_BASE_STARS") or row.get("CLINVAR_STARS")
    sig = "" if sig in (".", "NA") else sig
    return sig, _num(stars)


def evaluate(key: str, *, wes: tuple | None, wgs: tuple | None, row: dict | None, listed: str | None,
             ba1: set[str], ratios=RATIOS) -> dict:
    row = row or {}
    fraction = wes[0] / wes[1] if wes and wes[1] else None
    wgs_af = wgs[0] if wgs else None
    level = max(IC._level(fraction, IC.WES_LEVELS), IC._level(wgs_af, IC.WGS_LEVELS))
    old_level = max(IC._level(fraction, OLD_WES_LEVELS), IC._level(wgs_af, IC.WGS_LEVELS))
    if listed == "common":
        level = 2
    estimates = [x for x in (IC.carrier_af(fraction), wgs_af) if x is not None]
    inhouse_af = max(estimates) if estimates else None
    eas = [a for a in (_num(row.get("GNOMAD_G_EAS_AF")), _num(row.get("GNOMAD_E_EAS_AF"))) if a is not None]
    eas_af = max(eas) if eas else None
    pop = [a for a in (_num(row.get(k)) for k in _POP) if a is not None]
    sig, stars = _clinvar(row)
    plp = sig.strip().lower().replace("_", " ") in _PLP and stars is not None and stars >= 2
    in_ba1 = key in ba1
    old_exempt = plp and not (pop and max(pop) > OLD_CLINVAR_MAX_AF and not in_ba1)
    out = {
        "variant": key, "gene": _text(row.get("GENE")), "hgvs_c": _text(row.get("HGVS_C")).split(":")[-1],
        "hgvs_p": _text(row.get("HGVS_P")).split(":")[-1], "consequence": _text(row.get("CONSEQUENCE")),
        "wes_patients": wes[0] if wes else "", "wes_total": wes[1] if wes else "",
        "wes_fraction": "" if fraction is None else round(fraction, 4),
        "wgs_af": "" if wgs_af is None else wgs_af, "wgs_an": int(wgs[1]) if wgs else "",
        "inhouse_af": "" if inhouse_af is None else round(inhouse_af, 5),
        "eas_af": "" if eas_af is None else eas_af,
        "ratio": "" if not (inhouse_af and eas_af) else round(inhouse_af / eas_af, 2),
        "clinvar": f"{sig}({int(stars)}★)" if sig and stars is not None else sig,
        "clinvar_plp_2star": plp, "ba1_exception": in_ba1, "manual_list": listed or "",
        "level": level, "old_level": old_level,
        "old_penalised": bool(old_level and not old_exempt),
    }
    for ratio in ratios:
        explained = IC.explained_by_eas(inhouse_af, eas_af, ratio)
        exempt = listed == "keep" or (listed != "common" and (explained or in_ba1))
        out[f"penalised_x{ratio:g}"] = bool(level and not exempt)
    return out


def run(*, out_dir: Path, recurrence_db: Path, inhouse_vcf: Path, manual_db: Path, review_paths,
        ratios=RATIOS, workers: int = 8, progress=print) -> dict:
    out_dir.mkdir(parents=True, exist_ok=True)
    progress("[inhouse-common-review] WES recurrence table …")
    wes, total = wes_candidates(recurrence_db)
    progress(f"[inhouse-common-review]   {len(wes)} variants ≥2% of {total} WES patients")
    progress("[inhouse-common-review] in-house AF VCF …")
    wgs = wgs_candidates(inhouse_vcf)
    progress(f"[inhouse-common-review]   {len(wgs)} variants with in-house AF ≥2% (AN ≥{IC.WGS_MIN_AN})")
    data = LISTS.load()
    # The review covers WES and WGS together, so a variant counts as listed
    # when it is on the list for either assay (院內常見清單 first).
    lists = {name: {k for seq in LISTS.SEQS for k in data[name][seq]} for name in LISTS.LISTS}
    keys = set(wes) | set(wgs) | lists["common"] | lists["keep"]
    paths = list(review_paths)
    progress(f"[inhouse-common-review] scanning {len(paths)} review TSVs for {len(keys)} variants …")
    found = scan_reviews(paths, keys, workers=workers)
    marks = marked_counts(manual_db)
    from .acmg_engine.ref_store import load_ba1_exceptions
    ba1 = {k for k in (_key(x) for x in load_ba1_exceptions()) if k}
    rows = []
    for key in sorted(keys):
        listed = "common" if key in lists["common"] else "keep" if key in lists["keep"] else None
        hit = found.get(key) or {}
        item = evaluate(key, wes=(wes[key], total) if key in wes else None, wgs=wgs.get(key),
                        row=hit.get("row"), listed=listed, ba1=ba1, ratios=ratios)
        if not item["level"] and not listed:
            continue
        item["cases_in_review"] = hit.get("cases", 0)
        marked = marks.get(key) or Counter()
        item["marked_1"], item["marked_2"] = marked.get("1", 0), marked.get("2", 0)
        rows.append(item)
    columns = list(rows[0]) if rows else []
    with open(out_dir / "variants.tsv", "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    summary = summarise(rows, ratios, wes_total=total)
    (out_dir / "summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=1), encoding="utf-8")
    (out_dir / "report.md").write_text(report(rows, summary, ratios), encoding="utf-8")
    return summary


def summarise(rows, ratios, *, wes_total: int) -> dict:
    shown = [r for r in rows if r["cases_in_review"]]
    out = {"wes_patients": wes_total, "variants": len(rows), "in_review": len(shown),
           "level": dict(Counter(r["level"] for r in rows)), "old_penalised": sum(r["old_penalised"] for r in rows)}
    for ratio in ratios:
        col = f"penalised_x{ratio:g}"
        out[col] = sum(r[col] for r in rows)
        out[f"{col}_in_review"] = sum(r[col] for r in shown)
        out[f"{col}_clinvar_plp"] = sum(r[col] for r in shown if r["clinvar_plp_2star"])
        out[f"{col}_marked_1"] = sum(r[col] for r in shown if r["marked_1"])
    out["old_penalised_in_review"] = sum(r["old_penalised"] for r in shown)
    out["clinvar_plp_in_review"] = sum(r["clinvar_plp_2star"] for r in shown)
    return out


def _line(r, ratios) -> str:
    marks = f"{r['marked_1']}/{r['marked_2']}"
    decisions = " | ".join(("扣" if r[f"penalised_x{x:g}"] else "免") for x in ratios)
    return (f"| {r['gene']} | {r['hgvs_c']} {r['hgvs_p']} | {r['consequence']} | {r['wes_fraction']} | "
            f"{r['wgs_af']} | {r['inhouse_af']} | {r['eas_af']} | {r['ratio']} | {r['clinvar']} | {marks} | "
            f"{'扣' if r['old_penalised'] else '免'} | {decisions} |")


def report(rows, summary, ratios) -> str:
    head = ("| 基因 | HGVS | consequence | WES 比例 | WGS AF | 院內 AF 估計 | gnomAD 東亞 | 院內／東亞 | ClinVar | "
            "判讀 1/2 | 舊規則 | " + " | ".join(f"×{x:g}" for x in ratios) + " |\n|" + "---|" * (11 + len(ratios)) + "\n")
    shown = [r for r in rows if r["cases_in_review"]]
    lines = ["# 院內常見扣分：gnomAD 東亞豁免比較（唯讀）", "",
             f"WES 病人 {summary['wes_patients']} 位。院內常見（全體計算，不排除本人）{summary['variants']} 個變異，"
             f"其中 {summary['in_review']} 個出現在 review TSV（主畫面看得到）。", "",
             "新規則：第一級 WES ≥2%／WGS AF ≥2%、第二級 ≥5%；院內 AF（WGS AF 或 WES 帶有比例換算 1−√(1−f)）"
             "小於 ×N gnomAD 東亞 AF（genome／exome 取大）時不扣；ClinGen BA1 例外清單、真實致病變異清單不扣；院內常見清單一律扣（兩份清單 WES 與 WGS 任一有列即算）。"
             "舊規則：WES 第二級 10%，ClinVar ≥2★ P/LP 不扣（gnomAD >5% 時除外）。實際扣分另會先扣除 criteria 中已有的 BS1／BA1。", "",
             "## 扣分個數（出現在 review TSV 者）", "",
             f"- 舊規則：{summary['old_penalised_in_review']}"]
    for x in ratios:
        col = f"penalised_x{x:g}"
        lines.append(f"- 新規則 ×{x:g}：{summary[col + '_in_review']}（ClinVar ≥2★ P/LP {summary[col + '_clinvar_plp']}"
                     f" 個；曾被判讀者標第一類 {summary[col + '_marked_1']} 個）")
    lines += ["", f"ClinVar ≥2★ P/LP 共 {summary['clinvar_plp_in_review']} 個。", ""]
    plp = sorted((r for r in shown if r["clinvar_plp_2star"]), key=lambda r: (r["gene"], r["variant"]))
    lines += ["## ClinVar ≥2★ P/LP（舊規則一律不扣）", "", head + "\n".join(_line(r, ratios) for r in plp), ""]
    if len(ratios) >= 2:
        a, b = ratios[0], ratios[-1]
        diff = [r for r in shown if r[f"penalised_x{a:g}"] != r[f"penalised_x{b:g}"]]
        lines += [f"## ×{a:g} 與 ×{b:g} 結果不同（{len(diff)} 個）", "",
                  head + "\n".join(_line(r, ratios) for r in sorted(diff, key=lambda r: (r["gene"], r["variant"]))), ""]
    marked = [r for r in shown if r["marked_1"] and any(r[f"penalised_x{x:g}"] for x in ratios)]
    lines += [f"## 曾被判讀者標第一類、新規則會扣分（{len(marked)} 個）", "",
              head + "\n".join(_line(r, ratios) for r in sorted(marked, key=lambda r: (r["gene"], r["variant"]))), ""]
    lines += ["完整清單見 variants.tsv（不含檢體編號）。", ""]
    return "\n".join(lines)
