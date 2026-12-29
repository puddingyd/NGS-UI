"""CYP2D6 evidence rule (backend/app/services/cyp2d6_evidence.py), synthetic data."""
from __future__ import annotations

import csv
import json
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "backend"))
sys.path.insert(0, str(ROOT / "scripts" / "pgx_compare"))

from app.services import cyp2d6_evidence as E  # noqa: E402


def simulate(diplotype: str, depth: int = 60, scale: float = 1.0) -> dict:
    """Noise-free observations for a diplotype."""
    copies = [c for h in E.parse_diplotype(diplotype) for c in h]
    cn = {w: v * scale for w, v in E.expected_cn(copies).items()}
    sites = {}
    for pos, _ref, alt in E.site_keys():
        rng = E.expected_fraction(copies, pos, alt)
        f = 0.0 if rng is None else rng[0]
        sites[f"{pos}:{alt}"] = {"n": depth, "alt": round(f * depth)}
    return {"cn": cn, "sites": sites}


def test_parse_and_activity():
    haps = E.parse_diplotype("*10+*36x2/*41 (PASS)")
    assert [c.name for c in haps[0]] == ["*10", "*36", "*36"]
    assert E.activity("*1/*2") == 2.0
    assert E.phenotype(E.activity("*10/*10")) == "IM"
    assert E.phenotype(E.activity("*4/*5")) == "PM"
    assert E.phenotype(E.activity("*1/*1x3")) == "UM"
    assert E.phenotype(E.activity("*2/*75")) == "Indeterminate"
    with pytest.raises(E.ParseError):
        E.parse_diplotype("Unknown/Unknown")
    with pytest.raises(E.ParseError):
        E.parse_diplotype("None")
    assert len(E.parse_options("*1/*10+*36+*83;*1/*36x2+*39")) == 2


def test_same_diplotype_any_order():
    obs = simulate("*10+*36/*41")
    res = E.compare("*10+*36/*41", "*36+*10/*41", obs)
    assert res["verdict"] == "same_fit"


@pytest.mark.parametrize("truth,other", [
    ("*10+*36/*41", "*2/*36+*10"),      # StellarPGx misses *41
    ("*1/*5", "*1/*1"),                 # deletion
    ("*10/*49", "*10/*10"),
    ("*1/*2x2", "*1/*2"),               # duplication
    ("*10+*36/*36+*87", "*10/*36+*10x2"),
])
def test_truth_wins(truth, other):
    obs = simulate(truth)
    a = E.compare(truth, other, obs)
    b = E.compare(other, truth, obs)
    assert a["verdict"].startswith("dragen"), a
    assert b["verdict"].startswith("inhouse"), b


def test_conversion_counted_by_exon9():
    obs = simulate("*1/*36x2")
    res = E.compare("*1/*36x2", "*1/*1", obs)
    assert res["verdict"].startswith("dragen")


def test_conversion_alleles_absent_at_exon9_sites():
    # v2: *36 exon 9 reads map to CYP2D7, so the CYP2D6 pileup shows no
    # conversion alleles; high *36 counts must not be penalised for that.
    copies = [c for h in E.parse_diplotype("*10+*36/*10+*36x6") for c in h]
    assert E.expected_fraction(copies, 42126625, "G") == (0.0, 0.0)
    assert E.expected_fraction([E.make_copy("*36")], 42126625, "G") is None
    truth, other = "*10+*36/*10+*36x6", "*10/*10x7"
    obs = simulate(truth)
    assert E.compare(truth, other, obs)["verdict"].startswith("dragen")
    assert E.compare(other, truth, obs)["verdict"].startswith("inhouse")


def test_structural_and_ambiguous_states():
    # *13 states are open: only copy number matters
    obs = simulate("*1/*2")
    obs["cn"]["ex1"] = 1.15
    res = E.compare("*1/*13", "*1/*2", obs)
    assert res["verdict"].startswith("dragen")


def test_no_evidence_or_no_call():
    assert E.compare("*1/*1", "*1/*2", {})["verdict"] == "not_evaluable"
    assert E.compare("None", "*1/*2", simulate("*1/*2"))["verdict"] == "not_evaluable"


def test_explain_and_summarize():
    obs = simulate("*10+*36/*41")
    res = E.compare("*10+*36/*41", "*2/*36+*10", obs)
    s = E.summarize(res)
    assert s["verdict_zh"].endswith("DRAGEN")
    assert "rs28371725" in s["reasons"]


def test_pileup_parsing_and_indels():
    counts, indels = E.parse_pileup_column("^~A.a$C+2CAc-1Tt*")
    assert counts == {"A": 2, "C": 2, "G": 0, "T": 1}
    assert indels == {"+2CA": 1, "-1T": 1}
    assert E.site_counts(1, "TGA", "T", {"T": 10}, {"-2GA": 4}) == (10, 4)
    assert E.site_counts(1, "C", "CA", {"C": 10}, {"+1A": 3}) == (10, 3)
    assert E.site_counts(1, "C", "T", {"C": 6, "T": 4}, {}) == (10, 4)
    # samtools mpileup without -f prints deleted bases as N
    counts, indels = E.parse_pileup_column("C-3NNNc-3nnnCC-2NN")
    assert indels == {"-3NNN": 2, "-2NN": 1}
    assert E.site_counts(1, "CCTT", "C", counts, indels) == (4, 2)


def fake_runner(depth_gene: int = 60, base: int = 30, alt_at: dict | None = None):
    alt_at = alt_at or {}

    def run(cmd):
        if cmd[1] == "depth":
            region = cmd[cmd.index("-r") + 1]
            a, b = map(int, region.split(":")[1].split("-"))
            d = base if a == E.BASELINE[0] else depth_gene // 2
            step = 1000 if a == E.BASELINE[0] else 1
            return "".join(f"chr22\t{p}\t{d}\n" for p in range(a, b + 1, step))
        lines = []
        for pos, ref, alt in E.site_keys():
            n_alt = alt_at.get(pos, 0)
            bases = "." * (30 - n_alt) + alt[0] * n_alt if len(ref) == len(alt) == 1 else "." * 30
            lines.append(f"chr22\t{pos}\tN\t30\t{bases}\t{'I' * 30}")
        return "\n".join(lines) + "\n"
    return run


def test_collect_with_fake_samtools():
    obs = E.collect("x.bam", ["samtools"], fake_runner(alt_at={42127941: 15}))
    assert obs["base"] == 30
    assert abs(obs["cn"]["body"] - 2.0) < 1e-6
    assert obs["sites"]["42127941:A"] == {"n": 30, "alt": 15}


def test_site_noise_learned_from_identical_cases():
    # a recurring 0.2 background at one position in 10% of agreeing cases
    key = "42126938:T"
    cases = []
    for i in range(100):
        o = simulate("*1/*2")
        if i % 10 == 0:
            o["sites"][key] = {"n": 60, "alt": 12}
        cases.append(("*1/*2", o))
    info = E.learn_site_noise(cases)
    assert info["cases"] == 100
    assert 0.08 <= info["site_noise"][key] <= 0.11
    assert info["sites"][key]["elevated"] == 10
    assert len(info["site_noise"]) == 1           # other positions stay at the default
    hit = cases[0][1]
    assert not E.score(E.parse_diplotype("*1/*2"), hit)["fits"]
    p = dict(E.PARAMS, site_noise=info["site_noise"])
    assert E.score(E.parse_diplotype("*1/*2"), hit, p)["fits"]
    # too few cases -> nothing learned
    assert E.learn_site_noise(cases[:20])["site_noise"] == {}


def test_batch_rescore_only(tmp_path):
    per_gene = tmp_path / "per_gene.tsv"
    with open(per_gene, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["sample", "gene", "dragen", "m0_flt", "m0_flt=D"])
        w.writerow(["S1", "CYP2D6", "*10+*36/*41", "*2/*36+*10", "≠"])
        w.writerow(["S2", "CYP2D6", "*1/*1", "*1/*1", "="])
        w.writerow(["S3", "CYP2D6", "None", "*1/*1", "na"])
        w.writerow(["S1", "CYP2C19", "*1/*1", "*1/*1", "="])
    out = tmp_path / "out"
    (out / "obs").mkdir(parents=True)
    for sid, dip in (("S1", "*10+*36/*41"), ("S2", "*1/*1")):
        o = simulate(dip)
        o["version"] = E.OBS_VERSION
        (out / "obs" / f"{sid}.json").write_text(json.dumps(o))
    script = ROOT / "scripts" / "pgx_compare" / "cyp2d6_verify_batch.py"
    r = subprocess.run([sys.executable, str(script), "--per-gene", str(per_gene), "--out", str(out),
                        "--rescore-only", "--recall", ""], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr + r.stdout
    rows = {x["sample"]: x for x in csv.DictReader(open(out / "verdicts.tsv"), delimiter="\t")}
    assert rows["S1"]["group"] == "pheno_diff"
    assert rows["S1"]["verdict"].startswith("dragen")
    assert rows["S2"]["verdict"] == "same_fit"
    assert rows["S3"]["group"] == "no_call"
    noise = json.loads((out / "site_noise.json").read_text())
    assert noise["cases"] == 1 and noise["site_noise"] == {}


def test_third_party_parsers(tmp_path):
    import cyp2d6_third_party as T
    a = tmp_path / "s.aldy"
    a.write_text("#Sample\tGene\tSolutionID\tMajor\n"
                 "S\tCYP2D6\t1\t*1/*4\t*1;*4.021\t0\t*1\n"
                 "S\tCYP2D6\t1\t*1/*4\t*1;*4.021\t1\t*4.021\n"
                 "S\tCYP2D6\t2\t*1/*4+*68\t\t0\t*1\n")
    assert T.parse_aldy(a) == "*1/*4;*1/*4+*68"
    c = tmp_path / "c.tsv"
    c.write_text("Sample\tGenotype\tFilter\nA\t*1/*2\tPASS\nB\t*1_*2_*68\tNot_assigned_to_haplotypes\n")
    assert T.parse_cyrius(c) == {"A": "*1/*2", "B": "*1_*2_*68 (Not_assigned_to_haplotypes)"}
    p = T.parse_pypgx("\tGenotype\tPhenotype\nS1\t*1/*4.021\tIntermediate Metabolizer\n")
    assert p == {"S1": ("*1/*4.021", "Intermediate Metabolizer")}
    assert T.clean("*1 / *4.021 (x)") == "*1/*4"
