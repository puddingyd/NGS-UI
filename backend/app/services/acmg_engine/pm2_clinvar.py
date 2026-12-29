"""PM2 limits checked on every ClinVar variant of dominant genes (v10.114) or of
recessive-only genes (v10.129, ``inheritance="recessive"``).

The validation report (``validation.py``, section 7) compares rule variants on
the ClinVar ≥2★ variants seen in our cases only — a few hundred in dominant
genes.  This check uses every ClinVar P/LP and B/LB variant of the dominant
(``ad_like``) genes instead: gnomAD frequency on the engine's max-AF scale
(``gene_af.lookup_af`` / ``combine``) and, for each rulebook variant, whether
PM2 would be met (``engine.frequency_limits``, the same VCEP / gene / imprinted
/ default order as the engine).

What it answers: of the variants that a non-zero dominant PM2 limit newly
gives PM2 to (gnomAD 0 < AF ≤ limit), how many are pathogenic and how many
benign — a likelihood ratio that should reach about 2.08 for one Supporting
point.  Caveats are written into the report: part of the ClinVar P/LP labels
were themselves given with PM2 (circular), benign submissions are fewer and
lean to common / synonymous variants, and indels have no exome frequency
(dbNSFP holds SNVs only).
"""
from __future__ import annotations

import json
import math
import time
from collections import Counter, defaultdict
from pathlib import Path

from . import gene_af
from . import parse as P
from .engine import Context, _ad_like, _recessive_only, _vcep_allows, frequency_limits, gene_spec

PATHOGENIC = ("P", "LP")
BENIGN = ("B", "LB")
AF_BINS = ((0.0, "0（未出現）"), (1e-6, "≤1e-6"), (2e-6, "≤2e-6"), (5e-6, "≤5e-6"),
           (1e-5, "≤1e-5"), (2e-5, "≤2e-5"), (5e-5, "≤5e-5"), (1e-4, "≤1e-4"), (2e-4, "≤2e-4"),
           (5e-4, "≤5e-4"), (1e-3, "≤1e-3"), (5e-3, "≤5e-3"), (math.inf, ">5e-3"))
INHERITANCE_LABEL = {"dominant": "顯性基因（OMIM 遺傳模式全為顯性／X 性聯）",
                     "recessive": "隱性基因（OMIM 遺傳模式只有體染色體隱性）"}
KIND_CONSEQUENCE = {"lof": "stop_gained", "coding": "missense_variant", "noncoding": "intron_variant"}
KIND_LABEL = {"lof": "功能喪失型", "coding": "其他改變蛋白", "noncoding": "不改變蛋白"}
SUPPORTING_LR = 2.08


def collect(variant_summary: Path, min_stars: int = 2, genes: set | None = None) -> dict[str, dict]:
    """variant_key -> record with ``label`` "P" (P/LP) or "B" (B/LB).

    A variant listed with both labels (different rows) is left out; for
    duplicate rows of one label the highest star rating is kept."""
    out: dict[str, dict] = {}
    both: set[str] = set()
    for rec in gene_af.iter_plp(variant_summary, min_stars, genes, categories=PATHOGENIC + BENIGN):
        rec["label"] = "P" if rec["category"] in PATHOGENIC else "B"
        key = rec["variant_key"]
        old = out.get(key)
        if old is not None and old["label"] != rec["label"]:
            both.add(key)
        if old is None or rec["stars"] > old["stars"]:
            out[key] = rec
    for key in both:
        out.pop(key, None)
    return out


def _bin(af: float) -> str:
    for upper, label in AF_BINS:
        if af <= upper:
            return label
    return AF_BINS[-1][1]


def _lr(p_hit: int, p_total: int, b_hit: int, b_total: int) -> float | None:
    """Likelihood ratio with 0.5 added to the counts (no division by zero)."""
    if not p_total or not b_total:
        return None
    return ((p_hit + 0.5) / (p_total + 1)) / ((b_hit + 0.5) / (b_total + 1))


def _points(lr: float | None) -> float | None:
    return None if not lr or lr <= 0 else math.log(lr) / math.log(SUPPORTING_LR)


def pm2_met(rec: dict, limits: dict, spec: dict, book: dict | None = None) -> bool:
    """Engine's PM2 decision for a population frequency alone (no in-house recurrence,
    no ClinVar exemption from BS1: the label is what is being tested).  The
    recessive Supporting band (``pm2_supporting``) counts as met."""
    af = pm2_af = rec["af"]
    freq = (book or {}).get("frequency") or {}
    field = "af_v4_pop" if isinstance(freq.get("fallback_sources"), dict) else "af_v4"
    if freq.get("fallback_sources") and field in rec:
        pm2_af = rec[field]
        if (freq.get("fallback_scope") or "all") != "pm2":   # "pm2": BS1 still takes every source
            af = pm2_af
    if af and af > limits["bs1"] and _vcep_allows(spec, "BS1"):
        return False
    if not _vcep_allows(spec, "PM2"):
        return False
    return not pm2_af or pm2_af <= max(limits["pm2"], limits.get("pm2_supporting") or 0)


def _selected(ctx: Context, book: dict, inheritance: str):
    """True / False for the gene's inheritance, None when unknown."""
    ad_like = _ad_like(ctx, book)
    if ad_like is None:
        return None
    if inheritance == "recessive":
        return _recessive_only(ctx) and not ad_like
    return ad_like


def evaluate(records: dict[str, dict], books: dict[str, dict], refs, moi_fn,
             inheritance: str = "dominant") -> dict:
    """PM2 decision of every dominant- (or recessive-) gene record under each rulebook in ``books``.

    ``records`` need ``af`` (engine scale, 0 = absent).  Returns
    ``{"variants": [...], "genes": n, "skipped_not_ad": n}``."""
    moi_cache: dict[str, set | None] = {}
    first = next(iter(books.values()))
    variants = []
    skipped = Counter()
    for key, rec in records.items():
        gene = rec["gene"]
        if gene not in moi_cache:
            moi_cache[gene] = moi_fn(gene)
        ctx = Context(test_type="WES", moi=moi_cache[gene], refs=refs)
        selected = _selected(ctx, first, inheritance)
        if not selected:
            skipped["unknown_moi" if selected is None else f"not_{inheritance}"] += 1
            continue
        kind = gene_af.name_kind(rec.get("name") or "")
        row = {"CONSEQUENCE": KIND_CONSEQUENCE[kind]}
        decisions, sources = {}, {}
        for name, book in books.items():
            spec = gene_spec(ctx, book, gene)
            limits = frequency_limits(ctx, book, gene, key, spec, row)
            decisions[name] = pm2_met(rec, limits, spec, book)
            sources[name] = limits["pm2_source"]
        variants.append(dict(rec, kind=kind, pm2=decisions, source=sources))
    return {"variants": variants, "genes": len({v["gene"] for v in variants}),
            "skipped": dict(skipped)}


def summarise(variants: list[dict], books: dict[str, dict], imprinted: set[str], base: str = "current") -> dict:
    totals = Counter(v["label"] for v in variants)
    out = {"totals": dict(totals), "rules": {}, "bins": {}, "bins_by_kind": {}, "imprinted": {}}
    for name in books:
        met = Counter(v["label"] for v in variants if v["pm2"][name])
        new = Counter(v["label"] for v in variants if v["pm2"][name] and not v["pm2"][base])
        lost = Counter(v["label"] for v in variants if v["pm2"][base] and not v["pm2"][name])
        new_kind = defaultdict(Counter)
        for v in variants:
            if v["pm2"][name] and not v["pm2"][base]:
                new_kind[v["kind"]][v["label"]] += 1
        lr_all = _lr(met["P"], totals["P"], met["B"], totals["B"])
        lr_new = _lr(new["P"], totals["P"], new["B"], totals["B"]) if new else None
        out["rules"][name] = {
            "met_p": met["P"], "met_b": met["B"], "lr": lr_all, "points": _points(lr_all),
            "new_p": new["P"], "new_b": new["B"], "lost_p": lost["P"], "lost_b": lost["B"],
            "lr_new": lr_new, "points_new": _points(lr_new),
            "new_by_kind": {k: dict(c) for k, c in new_kind.items()},
        }
    by_bin = defaultdict(Counter)
    by_kind = defaultdict(lambda: defaultdict(Counter))
    kind_totals = defaultdict(Counter)
    for v in variants:
        b = _bin(v["af"])
        by_bin[b][v["label"]] += 1
        by_kind[v["kind"]][b][v["label"]] += 1
        kind_totals[v["kind"]][v["label"]] += 1
    for _, label in AF_BINS:
        c = by_bin.get(label, Counter())
        lr = _lr(c["P"], totals["P"], c["B"], totals["B"])
        out["bins"][label] = {"p": c["P"], "b": c["B"], "lr": lr}
    for kind, bins in by_kind.items():
        out["bins_by_kind"][kind] = {
            label: {"p": bins[label]["P"], "b": bins[label]["B"],
                    "lr": _lr(bins[label]["P"], kind_totals[kind]["P"], bins[label]["B"], kind_totals[kind]["B"])}
            for _, label in AF_BINS if label in bins}
        out["bins_by_kind"][kind]["_total"] = dict(kind_totals[kind])
    for gene in sorted(imprinted):
        rows = [v for v in variants if v["gene"] == gene]
        out["imprinted"][gene] = {
            "p": sum(v["label"] == "P" for v in rows), "b": sum(v["label"] == "B" for v in rows),
            "p_af": sorted((v["af"] for v in rows if v["label"] == "P" and v["af"] > 0), reverse=True)[:5],
            "b_af": sorted((v["af"] for v in rows if v["label"] == "B" and v["af"] > 0))[:5],
        }
    return out


def _fmt(x, digits: int = 2) -> str:
    if x is None:
        return "—"
    return f"{x:.{digits}f}"


def render(summary: dict, meta: dict) -> str:
    t = summary["totals"]
    lines = [
        f"# PM2：用 ClinVar 全部已知點位檢查{'隱性' if meta.get('inheritance') == 'recessive' else '顯性'}基因的 PM2 上限",
        "",
        f"- 產生時間：{meta.get('generated')}",
        f"- ClinVar：{meta.get('clinvar')}（≥{meta.get('min_stars')}★、germline、單一基因、GRCh38）",
        f"- {INHERITANCE_LABEL.get(meta.get('inheritance') or 'dominant')}：{meta.get('genes')} 個基因，"
        f"P/LP {t.get('P', 0)} 個、B/LB {t.get('B', 0)} 個",
        f"- 略過：{json.dumps(meta.get('skipped') or {}, ensure_ascii=False)}（遺傳模式未知或不符）",
        "- 頻率：與規則引擎相同的最大 AF（gnomAD genome 整體、dbNSFP exome／joint 整體與東亞）；未出現＝0。"
        "af_v2_fallback 規則只在 gnomAD 4.1（genome、joint）沒有值時才用 gnomAD 2.1.1 exome；"
        "af_v2_by_pop 依族群分開（2.1.1 東亞只在 4.1 沒有東亞頻率時才用）；"
        "_pm2 結尾者只用於 PM2，BS1 仍看全部來源。",
        "",
        "## 1. 各頻率區間的 P/LP 與 B/LB",
        "",
        "LR＝該區間佔 P/LP 的比例 ÷ 佔 B/LB 的比例（加 0.5 平滑）。一個 Supporting 約 LR 2.08、Moderate 約 4.33。",
        "",
        "| gnomAD 最大 AF | P/LP | B/LB | LR | 相當點數 |",
        "|---|---:|---:|---:|---:|",
    ]
    for label, c in summary["bins"].items():
        lines.append(f"| {label} | {c['p']} | {c['b']} | {_fmt(c['lr'])} | {_fmt(_points(c['lr']), 1)} |")
    lines += ["", "### 依變異類型（ClinVar 名稱判斷）", ""]
    for kind, bins in summary["bins_by_kind"].items():
        total = bins.get("_total", {})
        lines += [f"**{KIND_LABEL.get(kind, kind)}**（P/LP {total.get('P', 0)}、B/LB {total.get('B', 0)}）", "",
                  "| gnomAD 最大 AF | P/LP | B/LB | LR |", "|---|---:|---:|---:|"]
        for label, c in bins.items():
            if label != "_total":
                lines.append(f"| {label} | {c['p']} | {c['b']} | {_fmt(c['lr'])} |")
        lines.append("")
    lines += [
        "## 2. 各規則的 PM2",
        "",
        "「新增」＝目前規則沒有 PM2、這個規則有；新增部分的 LR 若明顯低於 2.08，表示這段頻率區間不足以給 Supporting。"
        "隱性基因的 pm2_rec_* 規則新增的是 Supporting 區間（原本 ≤0.02% 的 Moderate 不變）。",
        "",
        "| 規則 | PM2 P/LP | PM2 B/LB | LR | 新增 P/LP | 新增 B/LB | 新增部分 LR | 相當點數 | 移除 P/LP | 移除 B/LB |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for name, r in summary["rules"].items():
        lines.append(f"| {name} | {r['met_p']} | {r['met_b']} | {_fmt(r['lr'])} | {r['new_p']} | {r['new_b']} | "
                     f"{_fmt(r['lr_new'])} | {_fmt(r['points_new'], 1)} | {r['lost_p']} | {r['lost_b']} |")
    lines += ["", "新增部分依變異類型（P/LP／B/LB）：", ""]
    for name, r in summary["rules"].items():
        if r["new_by_kind"]:
            parts = [f"{KIND_LABEL.get(k, k)} {c.get('P', 0)}／{c.get('B', 0)}" for k, c in sorted(r["new_by_kind"].items())]
            lines.append(f"- {name}：" + "、".join(parts))
    if summary["imprinted"]:
        lines += ["", "## 3. 印記基因", "", "| 基因 | P/LP | B/LB | P/LP 中 AF>0 最高 5 個 | B/LB 中 AF>0 最低 5 個 |",
                  "|---|---:|---:|---|---|"]
    for gene, c in summary["imprinted"].items():
        pa = "、".join(f"{x:.2e}" for x in c["p_af"]) or "—"
        ba = "、".join(f"{x:.2e}" for x in c["b_af"]) or "—"
        lines.append(f"| {gene} | {c['p']} | {c['b']} | {pa} | {ba} |")
    lines += [
        "",
        "## 限制",
        "",
        "- 部分 ClinVar P/LP 的分類本身用了 PM2（循環），會使 P/LP 偏向 AF 很低；LR 可能偏高。",
        "- B/LB 提交較少且多是常見或同義變異；在 AF 很低的區間 B/LB 很少，LR 的不確定性大，請同時看個數。",
        "- 變異類型會混淆：極低 AF 區間 P/LP 多為功能喪失型、B/LB 多為同義或內含子；第 1 節的分類型表可分開看。",
        "- indel 只有 gnomAD genome 頻率（dbNSFP 只有 SNV），可能低估。",
        "- 只算族群頻率決定的 PM2（BS1／VCEP 規格會擋），不含院內重複出現；遺傳模式取 OMIM（基因層級＋疾病行）。",
    ]
    if meta.get("inheritance") == "recessive":
        lines += [
            "- 隱性基因的 B/LB 多半是較常見的帶因變異，ClinVar 對罕見隱性 missense 常停在 VUS；"
            "在 0.02%–0.1% 區間 P/LP 與 B/LB 的個數都不多，LR 只能看方向。",
            "- 隱性基因的 P/LP 有不少是始祖效應（founder）的常見致病變異，會讓較高頻率區間的 LR 偏高。",
        ]
    return "\n".join(lines) + "\n"


def write_outputs(out_dir: Path, summary: dict, meta: dict, variants: list[dict], books: dict[str, dict]) -> None:
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "report.md").write_text(render(summary, meta), encoding="utf-8")
    (out_dir / "summary.json").write_text(json.dumps({"meta": meta, "summary": summary}, ensure_ascii=False,
                                                     indent=2, default=str), encoding="utf-8")
    names = list(books)
    with open(out_dir / "variants.tsv", "w", encoding="utf-8") as handle:
        handle.write("\t".join(["variant_key", "gene", "name", "label", "stars", "kind", "af", "af_v4", "af_v4_pop"]
                               + [f"pm2:{n}" for n in names]) + "\n")
        for v in sorted(variants, key=lambda x: (x["gene"], x["variant_key"])):
            if not any(v["pm2"][n] != v["pm2"][names[0]] for n in names):
                continue                       # only the variants some rule changes
            handle.write("\t".join([v["variant_key"], v["gene"], v.get("name") or "", v["label"], str(v["stars"]),
                                    v["kind"], f"{v['af']:.3g}", f"{v.get('af_v4', v['af']):.3g}",
                                    f"{v.get('af_v4_pop', v['af']):.3g}"] + ["1" if v["pm2"][n] else "0" for n in names]) + "\n")


def run(*, variant_summary: Path, gnomad_dir: Path, dbnsfp: list[Path], out_dir: Path, refs, moi_fn,
        books: dict[str, dict], imprinted: set[str], min_stars: int = 2, threads: int = 4,
        progress=None, inheritance: str = "dominant") -> dict:
    say = progress or (lambda msg: None)
    started = time.time()
    say(f"讀取 ClinVar variant_summary（約 800 萬列，需數分鐘）：{variant_summary}")
    records = collect(variant_summary, min_stars)
    say(f"ClinVar P/LP＋B/LB ≥{min_stars}★：{len(records)} 個變異（{time.time() - started:.0f} 秒）")
    # genes of the tested inheritance only (the PM2 limit applies to them), before the AF lookup
    first = next(iter(books.values()))
    moi_cache: dict[str, set | None] = {}
    keep = {}
    for key, rec in records.items():
        gene = rec["gene"]
        if gene not in moi_cache:
            moi_cache[gene] = moi_fn(gene)
        if _selected(Context(moi=moi_cache[gene]), first, inheritance):
            keep[key] = rec
    say(f"{'隱性' if inheritance == 'recessive' else '顯性'}基因：{len(keep)} 個變異；查 gnomAD 頻率")
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    genome, extra = gene_af.lookup_af(keep, gnomad_dir=gnomad_dir, dbnsfp=dbnsfp, workdir_parent=out_dir,
                                      threads=threads, progress=say)
    for key, rec in keep.items():
        combined = gene_af.combine(genome.get(key), extra.get(key) or [])
        rec["af"], rec["af_v4"], rec["af_v4_pop"] = combined["af"], combined["af_v4"], combined["af_v4_pop"]
    result = evaluate(keep, books, refs, lambda g: moi_cache.get(g) if g in moi_cache else moi_fn(g), inheritance)
    skipped = Counter(result["skipped"])
    for key, rec in records.items():
        if key not in keep:
            skipped["unknown_moi" if not moi_cache.get(rec["gene"]) else f"not_{inheritance}"] += 1
    summary = summarise(result["variants"], books, imprinted if inheritance == "dominant" else set())
    meta = {"generated": time.strftime("%Y-%m-%d %H:%M"), "clinvar": str(variant_summary), "min_stars": min_stars,
            "inheritance": inheritance,
            "genes": result["genes"], "skipped": dict(skipped), "rules": list(books),
            "seconds": round(time.time() - started)}
    write_outputs(out_dir, summary, meta, result["variants"], books)
    return {"meta": meta, "summary": summary}
