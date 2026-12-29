"""CYP2D6 evidence check: which diplotype does the BAM support?

When DRAGEN (targeted.json, Cyrius-derived) and in-house (StellarPGx) give
different CYP2D6 diplotypes, this module checks both against read evidence
from the same BAM and says which one fits better.  It is advisory only: the
reviewer still decides.  Research use (2026-12-13); see
docs/research/pgx/PGX_INHOUSE_VS_DRAGEN.md.

Model (GRCh38, CYP2D6 on the minus strand of chr22):

* Every allele copy contributes reads to three windows: exon 1 (5' end),
  exons 2-8 (body) and exon 9 (3' end).  Normal alleles count 1 in each.
  CYP2D7-derived parts map mostly to CYP2D7, so they count only a small
  leakage weight: *36 / *83 (exon 9 conversion) -> exon 9 `leak9`;
  *13 (CYP2D7 5' end) -> exon 1 `leak1`; *68 (CYP2D6 exon 1 + CYP2D7 rest)
  -> exon 1 only; *5 (deletion) -> nothing.
* Copy number per window = 2 x mean depth / baseline median depth
  (chr22:41.8-42.1 Mb, MAPQ>=20).  The expected value is the sum of weights
  times a scale factor s (0.80-1.25, prior sd 0.10) fitted per diplotype, so
  total copy number between two integers stays undecided.
* At each PharmCAT definition position the expected ALT fraction is the
  weighted share of copies that carry the ALT (a range when a definition uses
  an IUPAC ambiguity code).  Exon 9 positions get extra noise (CYP2D7 reads).
  A *36 / *83 copy does not count at exon 9 positions (`conv_site9`, 0): its
  CYP2D7-derived exon 9 reads map to CYP2D7, so the CYP2D6 pileup never shows
  the conversion alleles (v2, from the 1,926-case run: observed 0.00 in every
  *36 case; v1 expected 0.27-0.47 and wrongly penalised the *36 counts).
* Some positions carry reads that are not explained by any CYP2D6 copy
  (CYP2D7 reads, a recurring artefact, dilution by other copies).  v3 learns
  this per position from cases where both callers agree (`learn_site_noise`):
  the 95th percentile of the distance between the observed ALT fraction and
  the expected range, halved, becomes that position's extra noise
  (`site_noise`, at most `noise_cap`), so a recurring 0.2 background no longer
  counts as evidence against either side.
* Score = sum of squared z values (copy number, scale prior, sites, each
  site capped).  The lower score fits better; the difference between the two
  diplotypes decides the verdict.

`collect()` reads the BAM with samtools; everything else is pure and testable.
"""
from __future__ import annotations

import json
import math
import re
import statistics
import subprocess
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Iterable

VERSION = "cyp2d6-evidence-v3"
# obs-v2: deletions are counted (samtools without -f prints deleted bases as
# N, so obs-v1 recorded 0 ALT reads at every deletion site). --rescore-only
# still reads v1 obs; a normal run collects them again.
OBS_VERSION = "cyp2d6-obs-v2"
OBS_VERSIONS = {"cyp2d6-evidence-v1", "cyp2d6-obs-v1", OBS_VERSION}
CHROM = "chr22"
BASELINE = (41_800_000, 42_100_000)
GENE = (42_126_400, 42_130_900)
# approximate CYP2D6 exons (GRCh38, minus strand)
EXONS = {
    "ex1": (42_130_610, 42_130_810), "ex2": (42_129_735, 42_129_910),
    "ex3": (42_129_030, 42_129_190), "ex4": (42_128_780, 42_128_945),
    "ex5": (42_128_170, 42_128_355), "ex6": (42_127_840, 42_127_985),
    "ex7": (42_127_445, 42_127_635), "ex8": (42_126_870, 42_126_985),
    "ex9": (42_126_560, 42_126_760),
}
WINDOWS = {                       # copy-number windows -> exons averaged
    "ex1": ("ex1",),
    "body": ("ex2", "ex3", "ex4", "ex5", "ex6", "ex7", "ex8"),
    "ex9": ("ex9",),
}
EX9_MAX = 42_126_850              # positions <= this are in the exon 9 zone
EX1_MIN = 42_130_300              # positions >= this are in the exon 1 zone

PARAMS = {
    "leak9": 0.25,                # exon 9 weight of a CYP2D7-converted copy
    "leak1": 0.15,                # exon 1 weight of a *13 copy
    "conv_site9": 0.0,            # exon 9 site weight of a *36 / *83 copy
    "scale_sd": 0.10,
    "scale_range": (0.80, 1.25),
    "cn_sd": {"ex1": (0.07, 0.15), "body": (0.06, 0.12), "ex9": (0.08, 0.25)},   # a*E + b
    "site_tau": {"ex1": 0.04, "body": 0.04, "ex9": 0.10},
    "site_cap": 25.0,
    "site_min_depth": 8,
    "decide": 5.0,                # score difference for "偏向"
    "strong": 15.0,               # score difference for "支持"
    "misfit_cn_z": 3.0,
    "misfit_site_z": 4.0,
    "site_noise": {},             # "pos:alt" -> extra sd, from learn_site_noise()
    "noise_quantile": 0.95,
    "noise_min_cases": 50,
    "noise_cap": 0.15,
}

CONVERSION = {"*36", "*83"}       # exon 9 from CYP2D7
STRUCTURAL = {"*5", "*13", "*68"}  # not in the PharmCAT SNV definitions

_DEF_PATH = Path(__file__).with_name("cyp2d6_definitions.json")
_DEFS: dict | None = None


def definitions() -> dict:
    global _DEFS
    if _DEFS is None:
        _DEFS = json.loads(_DEF_PATH.read_text())
    return _DEFS


class ParseError(ValueError):
    pass


@dataclass
class Copy:
    name: str
    weights: tuple[float, float, float]           # ex1, body, ex9
    states: dict[int, str] = field(default_factory=dict)   # pos -> alt or "?"
    site_weights: tuple[float, float, float] | None = None  # None = weights


def zone(pos: int) -> str:
    if pos <= EX9_MAX:
        return "ex9"
    if pos >= EX1_MIN:
        return "ex1"
    return "body"


_ZI = {"ex1": 0, "body": 1, "ex9": 2}


def base_name(token: str) -> str:
    """'*4.013' -> '*4'; '*10' -> '*10'."""
    m = re.match(r"^(\*\d+)", token.strip())
    if not m:
        raise ParseError(f"無法辨識的 allele：{token}")
    return m.group(1)


def make_copy(name: str, params: dict | None = None) -> Copy:
    p = params or PARAMS
    defs = definitions()["alleles"]
    if name == "*5":
        return Copy(name, (0.0, 0.0, 0.0))
    if name == "*13":
        # CYP2D7 5' end + CYP2D6 rest; the CYP2D6 part has many backbones
        # (PharmVar *13.001-), so its SNV states are left open.
        return Copy(name, (p["leak1"], 1.0, 1.0), {pos: "?" for pos in _positions()})
    if name == "*68":
        return Copy(name, (1.0, 0.0, 0.0), {pos: "?" for pos in _positions() if zone(pos) == "ex1"})
    if name not in defs:
        raise ParseError(f"PharmCAT 沒有 {name} 的定義")
    st = {int(k): v for k, v in defs[name].items()}
    if name in CONVERSION:
        return Copy(name, (1.0, 1.0, p["leak9"]), st, (1.0, 1.0, p.get("conv_site9", 0.0)))
    return Copy(name, (1.0, 1.0, 1.0), st)


def _positions() -> list[int]:
    return [v["pos"] for v in definitions()["variants"]]


def parse_haplotype(text: str, params: dict | None = None) -> list[Copy]:
    copies = []
    for part in text.split("+"):
        part = part.strip()
        if not part:
            raise ParseError(f"空的 allele：{text}")
        m = re.match(r"^(\*[\w.]+?)(?:x(≥)?(\d+))?$", part)
        if not m:
            raise ParseError(f"無法辨識的 allele：{part}")
        n = int(m.group(3)) if m.group(3) else 1
        name = base_name(m.group(1))
        copies += [make_copy(name, params) for _ in range(n)]
    return copies


def parse_diplotype(text: str | None, params: dict | None = None) -> list[list[Copy]]:
    """'*10+*36/*41' -> [[*10, *36], [*41]]; raises ParseError for no-calls."""
    t = (text or "").strip()
    t = re.sub(r"\s*\(.*\)\s*$", "", t)          # DRAGEN "(PASS)"
    if not t or t.lower() in ("none", "unknown/unknown", "—", "-", "na", "n/a") or "?" in t:
        raise ParseError(f"沒有結果：{text}")
    if ";" in t or "_" in t:
        raise ParseError(f"多個可能結果：{text}")
    haps = t.split("/")
    if len(haps) != 2:
        raise ParseError(f"不是兩條 haplotype：{text}")
    return [parse_haplotype(h, params) for h in haps]


def parse_options(text: str | None, params: dict | None = None) -> list[list[list[Copy]]]:
    """DRAGEN may list several diplotypes separated by ';'."""
    t = re.sub(r"\s*\(.*\)\s*$", "", (text or "").strip())
    if ";" not in t:
        return [parse_diplotype(t, params)]
    return [parse_diplotype(part, params) for part in t.split(";") if part.strip()]


def signature(haps: list[list[Copy]]) -> tuple:
    """Diplotypes with the same copies (any phase) give the same evidence."""
    return tuple(sorted(c.name for h in haps for c in h))


# ---------------------------------------------------------------- activity

def _act(name: str) -> float | None:
    v = definitions()["activity"].get(name)
    if v in (None, "n/a"):
        return None
    try:
        return float(str(v).replace("≥", ""))
    except ValueError:
        return None


def activity(text: str | None) -> float | None:
    """CPIC/PharmCAT activity score; None = Indeterminate or no call."""
    t = re.sub(r"\s*\(.*\)\s*$", "", (text or "").strip())
    if ";" in t:
        vals = {activity(part) for part in t.split(";")}
        return vals.pop() if len(vals) == 1 else None
    try:
        haps = parse_diplotype(t)
    except ParseError:
        return None
    total = 0.0
    for h in haps:
        for c in h:
            v = _act(c.name)
            if v is None:
                return None
            total += v
    return total


def phenotype(score: float | None) -> str:
    if score is None:
        return "Indeterminate"
    if score == 0:
        return "PM"
    if score < 1.25:
        return "IM"
    if score <= 2.25:
        return "NM"
    return "UM"


# ---------------------------------------------------------------- scoring

def expected_cn(copies: list[Copy]) -> dict[str, float]:
    return {w: sum(c.weights[_ZI[w]] for c in copies) for w in WINDOWS}


def expected_fraction(copies: list[Copy], pos: int, alt: str) -> tuple[float, float] | None:
    zi = _ZI[zone(pos)]
    tot = lo = hi = 0.0
    for c in copies:
        w = (c.site_weights or c.weights)[zi]
        if w <= 0:
            continue
        tot += w
        s = c.states.get(pos)
        if s == alt:
            lo += w
            hi += w
        elif s == "?":
            hi += w
    if tot <= 0:
        return None
    return lo / tot, hi / tot


def _cn_terms(copies: list[Copy], cn: dict[str, float], params: dict) -> tuple[float, float, list]:
    exp = expected_cn(copies)
    lo, hi = params["scale_range"]
    best = None
    steps = int(round((hi - lo) / 0.01))
    for i in range(steps + 1):
        s = lo + i * 0.01
        terms = [("scale", 1.0, s, (s - 1.0) / params["scale_sd"])]
        for w in WINDOWS:
            if w not in cn or cn[w] is None:
                continue
            a, b = params["cn_sd"][w]
            e = exp[w] * s
            terms.append((f"cn_{w}", e, cn[w], (cn[w] - e) / (a * exp[w] + b)))
        total = sum(t[3] ** 2 for t in terms)
        if best is None or total < best[0]:
            best = (total, s, terms)
    return best


def score(haps: list[list[Copy]], obs: dict, params: dict | None = None) -> dict:
    """Fit one diplotype to observations; lower score = better fit."""
    p = params or PARAMS
    copies = [c for h in haps for c in h]
    total_cn, s, cn_terms = _cn_terms(copies, obs.get("cn") or {}, p)
    site_terms = []
    for key, rec in (obs.get("sites") or {}).items():
        pos, alt = key.split(":") if isinstance(key, str) else key
        pos = int(pos)
        n = int(rec.get("n") or 0)
        if n < p["site_min_depth"]:
            continue
        rng = expected_fraction(copies, pos, alt)
        if rng is None:
            continue
        f = int(rec.get("alt") or 0) / n
        lo, hi = rng
        if lo <= f <= hi:
            continue
        near = lo if f < lo else hi
        q = min(max(near, 0.02), 0.98)
        tau = max(p["site_tau"][zone(pos)], (p.get("site_noise") or {}).get(f"{pos}:{alt}", 0.0))
        sd = math.sqrt(q * (1 - q) / n + tau ** 2)
        z = (f - near) / sd
        site_terms.append((f"{pos}:{alt}", (lo, hi), f, z, n))
    site_total = sum(min(t[3] ** 2, p["site_cap"]) for t in site_terms)
    worst_cn = max((abs(t[3]) for t in cn_terms if t[0] != "scale"), default=0.0)
    worst_site = max((abs(t[3]) for t in site_terms), default=0.0)
    return {
        "score": total_cn + site_total,
        "scale": s,
        "cn_terms": cn_terms,
        "site_terms": sorted(site_terms, key=lambda t: -abs(t[3])),
        "fits": worst_cn <= p["misfit_cn_z"] and worst_site <= p["misfit_site_z"],
        "worst_cn_z": worst_cn,
        "worst_site_z": worst_site,
    }


def compare(dragen: str | None, inhouse: str | None, obs: dict, params: dict | None = None) -> dict:
    """Verdict for one sample.

    verdict: same_fit / same_misfit / dragen / dragen_strong / inhouse /
    inhouse_strong / both_fit / neither_fit / not_evaluable
    """
    p = params or PARAMS
    out = {"version": VERSION, "dragen": dragen, "inhouse": inhouse,
           "dragen_activity": activity(dragen), "inhouse_activity": activity(inhouse)}
    out["dragen_phenotype"] = phenotype(out["dragen_activity"]) if dragen else ""
    out["inhouse_phenotype"] = phenotype(out["inhouse_activity"]) if inhouse else ""
    options = {}
    for side, text in (("dragen", dragen), ("inhouse", inhouse)):
        try:
            options[side] = parse_options(text, p)
        except ParseError as exc:
            out[f"{side}_error"] = str(exc)
    if len(options) < 2 or not obs.get("cn"):
        out["verdict"] = "not_evaluable"
        out["delta"] = None
        if not obs.get("cn"):
            out["reason"] = "沒有 BAM 證據"
        return out
    parsed, res = {}, {}
    for side, opts in options.items():
        best = min(((score(h, obs, p), h) for h in opts), key=lambda x: x[0]["score"])
        res[side], parsed[side] = best
        if len(opts) > 1:
            out[f"{side}_options"] = len(opts)
    out["dragen_fit"] = res["dragen"]
    out["inhouse_fit"] = res["inhouse"]
    delta = res["inhouse"]["score"] - res["dragen"]["score"]
    out["delta"] = delta
    if signature(parsed["dragen"]) == signature(parsed["inhouse"]):
        out["verdict"] = "same_fit" if res["dragen"]["fits"] else "same_misfit"
    elif delta >= p["strong"]:
        out["verdict"] = "dragen_strong"
    elif delta >= p["decide"]:
        out["verdict"] = "dragen"
    elif delta <= -p["strong"]:
        out["verdict"] = "inhouse_strong"
    elif delta <= -p["decide"]:
        out["verdict"] = "inhouse"
    elif res["dragen"]["fits"] and res["inhouse"]["fits"]:
        out["verdict"] = "both_fit"
    elif not res["dragen"]["fits"] and not res["inhouse"]["fits"]:
        out["verdict"] = "neither_fit"
    else:
        out["verdict"] = "undecided"
    return out


def site_residuals(haps: list[list[Copy]], obs: dict, params: dict | None = None) -> dict[str, float]:
    """Observed ALT fraction minus the nearest expected bound (0 inside the range)."""
    p = params or PARAMS
    copies = [c for h in haps for c in h]
    out = {}
    for key, rec in (obs.get("sites") or {}).items():
        pos, alt = key.split(":")
        n = int(rec.get("n") or 0)
        if n < p["site_min_depth"]:
            continue
        rng = expected_fraction(copies, int(pos), alt)
        if rng is None:
            continue
        f = int(rec.get("alt") or 0) / n
        lo, hi = rng
        out[key] = 0.0 if lo <= f <= hi else f - (lo if f < lo else hi)
    return out


def learn_site_noise(cases: Iterable[tuple[str, dict]], params: dict | None = None) -> dict:
    """Per-position extra noise from cases where both callers give the same diplotype.

    cases: (diplotype, obs).  Returns {"site_noise": {key: sd}, "sites": {key:
    {"n", "q", "elevated"}}}; only positions whose noise exceeds the zone default
    are kept in site_noise.
    """
    p = dict(params or PARAMS)
    p["site_noise"] = {}
    res = {}
    used = 0
    for text, obs in cases:
        if not obs or not obs.get("cn"):
            continue
        try:
            opts = parse_options(text, p)
        except ParseError:
            continue
        best = min(opts, key=lambda h: score(h, obs, p)["score"])
        used += 1
        for key, r in site_residuals(best, obs, p).items():
            res.setdefault(key, []).append(abs(r))
    noise, sites = {}, {}
    for key, vals in sorted(res.items(), key=lambda kv: int(kv[0].split(":")[0])):
        if len(vals) < p["noise_min_cases"]:
            continue
        vals.sort()
        q = vals[min(len(vals) - 1, int(math.ceil(p["noise_quantile"] * len(vals))) - 1)]
        tau = min(q / 2, p["noise_cap"])
        sites[key] = {"n": len(vals), "q": round(q, 4),
                      "elevated": sum(1 for v in vals if v > 0.1)}
        if tau > p["site_tau"][zone(int(key.split(":")[0]))]:
            noise[key] = round(tau, 4)
    return {"cases": used, "site_noise": noise, "sites": sites}


VERDICT_ZH = {
    "dragen_strong": "支持 DRAGEN",
    "dragen": "偏向 DRAGEN",
    "inhouse_strong": "支持 in-house",
    "inhouse": "偏向 in-house",
    "both_fit": "兩邊都吻合，無法區分",
    "neither_fit": "兩邊都不符",
    "undecided": "無法判定",
    "same_fit": "兩邊相同，證據吻合",
    "same_misfit": "兩邊相同，但證據不符",
    "not_evaluable": "無法評估",
}


def explain(result: dict, top: int = 4) -> list[str]:
    """Short reasons: the largest misfits of the losing side."""
    lines = []
    for side, label in (("dragen", "DRAGEN"), ("inhouse", "in-house")):
        fit = result.get(f"{side}_fit")
        if not fit:
            continue
        bad = [t for t in fit["cn_terms"] if t[0] != "scale" and abs(t[3]) >= 2]
        for name, e, o, z in bad[:top]:
            lines.append(f"{label} {name.replace('cn_', '拷貝數 ')} 預期 {e:.2f}，實際 {o:.2f}（z {z:+.1f}）")
        for key, (lo, hi), f, z, n in fit["site_terms"][:top]:
            if abs(z) < 2:
                continue
            rng = f"{lo:.2f}" if abs(hi - lo) < 1e-9 else f"{lo:.2f}–{hi:.2f}"
            lines.append(f"{label} {site_label(key)} ALT 比例預期 {rng}，實際 {f:.2f}（{n} reads，z {z:+.1f}）")
    return lines


def site_label(key: str) -> str:
    pos, alt = key.split(":")
    for v in definitions()["variants"]:
        if v["pos"] == int(pos):
            return f"{v.get('rsid') or 'chr22:' + pos}"
    return f"chr22:{pos}"


# ---------------------------------------------------------------- BAM evidence

def site_keys() -> list[tuple[int, str, str]]:
    """(pos, ref, alt) for every PharmCAT definition position and ALT."""
    out = []
    for v in definitions()["variants"]:
        for alt in v["alts"]:
            out.append((v["pos"], v["ref"], alt))
    return out


def parse_pileup_column(bases: str, ref: str = "") -> tuple[dict[str, int], dict[str, int]]:
    """samtools mpileup base string -> (base counts, indel token counts).

    Without -f samtools prints read bases as letters; '.'/',' (reference
    matches, only with -f) count as `ref`.

    Indel tokens are '+2CA' / '-3AGG' (upper case), attached to the base
    before them, i.e. to the VCF anchor position.
    """
    counts = {b: 0 for b in "ACGT"}
    indels: dict[str, int] = {}
    i = 0
    n = len(bases)
    while i < n:
        ch = bases[i]
        if ch == "^":
            i += 2
            continue
        if ch == "$":
            i += 1
            continue
        if ch in "+-":
            j = i + 1
            num = ""
            while j < n and bases[j].isdigit():
                num += bases[j]
                j += 1
            k = int(num or 0)
            tok = ch + str(k) + bases[j:j + k].upper()
            indels[tok] = indels.get(tok, 0) + 1
            i = j + k
            continue
        up = ch.upper()
        if up in ".," and ref:
            up = ref.upper()
        if up in counts:
            counts[up] += 1
        i += 1
    return counts, indels


def site_counts(pos: int, ref: str, alt: str, counts: dict[str, int], indels: dict[str, int]) -> tuple[int, int]:
    """(depth, alt reads) for a VCF-style ref/alt at an anchor position."""
    depth = sum(counts.values())
    if len(ref) == 1 and len(alt) == 1:
        return depth, counts.get(alt.upper(), 0)
    if len(ref) > len(alt) and ref.startswith(alt):
        # Without -f, samtools prints the deleted bases as N ("-3NNN"), so a
        # deletion matches on its length when the bases are unknown.
        size = len(ref) - len(alt)
        seq = ref[len(alt):].upper()
        return depth, indels.get(f"-{size}{seq}", 0) + indels.get(f"-{size}{'N' * size}", 0)
    elif len(alt) > len(ref) and alt.startswith(ref):
        tok = f"+{len(alt) - len(ref)}{alt[len(ref):].upper()}"
    else:
        return depth, 0
    return depth, indels.get(tok, 0)


Runner = Callable[[list[str]], str]


def _run(cmd: list[str]) -> str:
    return subprocess.run(cmd, check=False, capture_output=True, text=True).stdout


def _depths(samtools: list[str], bam: str, region: tuple[int, int], mapq: int, run: Runner) -> dict[int, int]:
    out = run(samtools + ["depth", "-a", "-Q", str(mapq), "-r", f"{CHROM}:{region[0]}-{region[1]}", bam])
    vals = {}
    for line in out.splitlines():
        f = line.split("\t")
        if len(f) >= 3 and f[1].isdigit() and f[2].isdigit():
            vals[int(f[1])] = int(f[2])
    return vals


def collect(bam: str, samtools: list[str], run: Runner = _run) -> dict:
    """Observations from a WGS BAM (DRAGEN or in-house, GRCh38)."""
    base_vals = list(_depths(samtools, bam, BASELINE, 20, run).values())
    base = float(statistics.median(base_vals)) if base_vals else 0.0
    gene = _depths(samtools, bam, GENE, 0, run)
    exon_cn = {}
    for name, (a, b) in EXONS.items():
        vals = [gene.get(i, 0) for i in range(a, b + 1)]
        exon_cn[name] = round(2 * (sum(vals) / len(vals)) / base, 4) if base else None
    cn = {}
    for w, names in WINDOWS.items():
        vals = [exon_cn[n] for n in names if exon_cn.get(n) is not None]
        cn[w] = round(sum(vals) / len(vals), 4) if vals else None
    keys = site_keys()
    wanted = {pos: ref[0] for pos, ref, _ in keys}
    pile = run(samtools + ["mpileup", "-B", "-Q", "0", "-q", "0", "-d", "100000",
                           "-r", f"{CHROM}:{GENE[0]}-{GENE[1]}", bam])
    cols = {}
    for line in pile.splitlines():
        f = line.split("\t")
        if len(f) >= 5 and f[1].isdigit() and int(f[1]) in wanted:
            cols[int(f[1])] = parse_pileup_column(f[4], wanted[int(f[1])])
    sites = {}
    for pos, ref, alt in keys:
        counts, indels = cols.get(pos, ({b: 0 for b in "ACGT"}, {}))
        n, k = site_counts(pos, ref, alt, counts, indels)
        sites[f"{pos}:{alt}"] = {"n": n, "alt": k}
    return {"version": OBS_VERSION, "bam": bam, "base": base, "cn": cn,
            "exon_cn": exon_cn, "sites": sites}


def summarize(result: dict) -> dict:
    """Flat dict for TSV / API output."""
    d, h = result.get("dragen_fit") or {}, result.get("inhouse_fit") or {}
    return {
        "verdict": result.get("verdict"),
        "verdict_zh": VERDICT_ZH.get(result.get("verdict"), ""),
        "delta": "" if result.get("delta") is None else f"{result['delta']:.1f}",
        "dragen": result.get("dragen") or "",
        "inhouse": result.get("inhouse") or "",
        "dragen_phenotype": result.get("dragen_phenotype", ""),
        "inhouse_phenotype": result.get("inhouse_phenotype", ""),
        "dragen_score": f"{d['score']:.1f}" if d else "",
        "inhouse_score": f"{h['score']:.1f}" if h else "",
        "dragen_fits": "" if not d else ("yes" if d["fits"] else "no"),
        "inhouse_fits": "" if not h else ("yes" if h["fits"] else "no"),
        "reasons": " | ".join(explain(result)),
        "error": "; ".join(x for x in (result.get("dragen_error"), result.get("inhouse_error")) if x),
    }


def iter_results(rows: Iterable[tuple[str, str, str, dict]], params: dict | None = None):
    for sid, dragen, inhouse, obs in rows:
        yield sid, compare(dragen, inhouse, obs, params)
