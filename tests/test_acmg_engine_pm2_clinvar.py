"""ClinVar-wide check of the dominant PM2 limit (v10.114) — synthetic variant_summary only."""
import subprocess

from app.services.acmg_engine import StaticReferences, gene_af, pm2_clinvar, validation
from app.services.acmg_engine.engine import load_rulebook

from test_acmg_engine_gene_af import ONE, TWO, _summary, _sv


def _books():
    # the rules before v1.18 (dominant PM2 limit 0) as "current"
    base = validation.merge_rulebook(load_rulebook(), validation.RULE_VARIANTS["pm2_ad_off"])
    return {"current": base,
            "pm2_ad5e-06": validation.merge_rulebook(base, validation.RULE_VARIANTS["pm2_ad5e-06"]),
            "pm2_ad5e-06+imprinted": validation.merge_rulebook(base, validation.RULE_VARIANTS["pm2_ad5e-06+imprinted"])}


def test_collect_keeps_both_labels_and_drops_contradictions(tmp_path):
    path = _summary(tmp_path, [
        _sv("NM_1(AAA):c.1C>T (p.Arg1Ter)", "AAA", "Pathogenic", TWO, "1", "100", "C", "T"),
        _sv("NM_1(AAA):c.2C>T (p.Leu2=)", "AAA", "Benign", TWO, "1", "200", "C", "T"),
        _sv("NM_1(AAA):c.3C>T", "AAA", "Likely benign", ONE, "1", "300", "C", "T"),          # 1★ only
        _sv("NM_1(AAA):c.4C>T", "AAA", "Pathogenic", TWO, "1", "400", "C", "T"),
        _sv("NM_1(AAA):c.4C>T", "AAA", "Benign", TWO, "1", "400", "C", "T"),                 # contradiction
        _sv("NM_1(AAA):c.5C>T", "AAA", "Uncertain significance", TWO, "1", "500", "C", "T"),
    ])
    recs = pm2_clinvar.collect(path, min_stars=2)
    assert {k: r["label"] for k, r in recs.items()} == {"chr1-100-C-T": "P", "chr1-200-C-T": "B"}
    assert set(pm2_clinvar.collect(path, min_stars=1)) == {"chr1-100-C-T", "chr1-200-C-T", "chr1-300-C-T"}


def test_evaluate_and_summarise_counts_new_pm2():
    def rec(key, gene, label, af, name):
        return {"variant_key": key, "gene": gene, "label": label, "af": af, "name": name, "stars": 2}

    records = {r["variant_key"]: r for r in [
        rec("chr1-1-C-T", "DOM", "P", 0.0, "c.1C>T (p.Arg1Ter)"),       # absent: PM2 under every rule
        rec("chr1-2-C-T", "DOM", "P", 3e-6, "c.2C>T (p.Arg2Ter)"),      # newly PM2 at 5e-6
        rec("chr1-3-C-T", "DOM", "B", 4e-6, "c.3C>T (p.Leu3=)"),        # newly PM2 at 5e-6
        rec("chr1-4-C-T", "DOM", "B", 1e-3, "c.4C>T (p.Leu4=)"),        # never
        rec("chr1-5-C-T", "REC", "P", 0.0, "c.5C>T (p.Arg5Ter)"),       # recessive gene: skipped
        rec("chr1-6-C-T", "MAGEL2", "P", 8e-6, "c.6dup (p.Gln6fs)"),    # imprinted: 2 × 5e-6
    ]}
    moi = {"DOM": {"AD"}, "MAGEL2": {"AD"}, "REC": {"AR"}}
    books = _books()
    result = pm2_clinvar.evaluate(records, books, StaticReferences(), moi.get)
    assert result["skipped"] == {"not_dominant": 1} and result["genes"] == 2
    pm2 = {v["variant_key"]: v["pm2"] for v in result["variants"]}
    assert pm2["chr1-1-C-T"] == {"current": True, "pm2_ad5e-06": True, "pm2_ad5e-06+imprinted": True}
    assert pm2["chr1-2-C-T"]["current"] is False and pm2["chr1-2-C-T"]["pm2_ad5e-06"] is True
    assert pm2["chr1-6-C-T"] == {"current": False, "pm2_ad5e-06": False, "pm2_ad5e-06+imprinted": True}
    summary = pm2_clinvar.summarise(result["variants"], books, {"MAGEL2"})
    rule = summary["rules"]["pm2_ad5e-06"]
    assert (rule["new_p"], rule["new_b"], rule["lost_p"]) == (1, 1, 0)
    assert summary["rules"]["pm2_ad5e-06+imprinted"]["new_p"] == 2
    assert summary["bins"]["≤5e-6"] == {"p": 1, "b": 1, "lr": summary["bins"]["≤5e-6"]["lr"]}
    assert summary["imprinted"]["MAGEL2"]["p_af"] == [8e-6]
    text = pm2_clinvar.render(summary, {"generated": "t", "genes": 2})
    assert "pm2_ad5e-06+imprinted" in text and "MAGEL2" in text


def test_run_writes_report(tmp_path, monkeypatch):
    path = _summary(tmp_path, [
        _sv("NM_1(DOM):c.1C>T (p.Arg1Ter)", "DOM", "Pathogenic", TWO, "1", "100", "C", "T"),
        _sv("NM_1(DOM):c.2C>T (p.Leu2=)", "DOM", "Benign", TWO, "1", "200", "C", "T"),
    ])
    gdir = tmp_path / "gnomad"
    gdir.mkdir()
    (gdir / "gnomad.genomes.v4.1.sites.chr1.vcf.bgz").write_bytes(b"")

    def fake_run(cmd, **kwargs):
        out = "chr1\t200\tC\tT\t0.000004\t.\t0.000004\tnfe\n" if cmd[0] == "bcftools" else ""
        return subprocess.CompletedProcess(cmd, 0, out, "")

    monkeypatch.setattr(gene_af.subprocess, "run", fake_run)
    out = tmp_path / "out"
    result = pm2_clinvar.run(variant_summary=path, gnomad_dir=gdir, dbnsfp=[], out_dir=out,
                             refs=StaticReferences(), moi_fn=lambda g: {"AD"}, books=_books(),
                             imprinted={"MAGEL2"}, threads=1)
    assert result["summary"]["totals"] == {"P": 1, "B": 1}
    assert result["summary"]["rules"]["pm2_ad5e-06"]["new_b"] == 1
    assert (out / "report.md").is_file() and (out / "summary.json").is_file()
    lines = (out / "variants.tsv").read_text().splitlines()
    assert len(lines) == 2 and lines[1].startswith("chr1-200-C-T")
