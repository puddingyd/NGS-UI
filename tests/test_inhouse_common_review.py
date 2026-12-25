"""Read-only 院內常見 review (v10.145): old rule vs gnomAD EAS × 2 / × 3."""
import gzip
import sqlite3

from app.services import inhouse_common_review as R
from app.services.acmg_engine.recurrence import WesRecurrence


def _review(path, rows):
    cols = ["CHROM", "POS", "REF", "ALT", "GENE", "HGVS_C", "HGVS_P", "CONSEQUENCE", "GNOMAD_G_AF",
            "GNOMAD_G_EAS_AF", "GNOMAD_E_AF", "GNOMAD_E_EAS_AF", "CLINVAR_SIG", "CLINVAR_STARS"]
    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for row in rows:
            fh.write("\t".join(str(row.get(c, ".")) for c in cols) + "\n")


def test_review_compares_rules(tmp_path, monkeypatch):
    monkeypatch.setattr("shutil.which", lambda name: None)       # pure-Python VCF reader
    monkeypatch.setenv("NGS_UI_INHOUSE_COMMON_LISTS", str(tmp_path / "lists.json"))
    db = WesRecurrence(tmp_path / "rec.sqlite")
    for i in range(100):
        keys = []
        if i < 8:
            keys.append("chr1-100-A-G")        # 8% WES: level 2 now, level 1 before
        if i < 3:
            keys.append("chr2-200-C-T")        # 3%: ClinVar P 2★, EAS explains at ×3 but not ×2
        db.upsert_sample(f"23WE{i:04d}", f"mrn:{i}", {}, keys)
    db.close()
    vcf = tmp_path / "af.vcf.gz"
    with gzip.open(vcf, "wt") as fh:
        fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        fh.write("chr3\t300\t.\tGA\tG\t.\t.\tINHOUSE_AC=200;INHOUSE_AN=2800;INHOUSE_AF=0.0714\n")
        fh.write("chr3\t400\t.\tA\tT\t.\t.\tINHOUSE_AC=10;INHOUSE_AN=2800;INHOUSE_AF=0.0036\n")
    manual = tmp_path / "manual.sqlite"
    conn = sqlite3.connect(manual)
    conn.execute("CREATE TABLE observations (genome_build TEXT, variant_id TEXT, sample_id TEXT, status TEXT)")
    conn.execute("INSERT INTO observations VALUES ('hg38','chr2-200-C-T','25WE0001','1')")
    conn.commit()
    conn.close()
    review = tmp_path / "a.review.tsv"
    _review(review, [
        {"CHROM": "chr1", "POS": 100, "REF": "A", "ALT": "G", "GENE": "G1", "GNOMAD_G_EAS_AF": 0.001},
        {"CHROM": "chr2", "POS": 200, "REF": "C", "ALT": "T", "GENE": "G2", "GNOMAD_E_EAS_AF": 0.006,
         "CLINVAR_SIG": "Pathogenic", "CLINVAR_STARS": 2},
        {"CHROM": "chr3", "POS": 300, "REF": "GA", "ALT": "G", "GENE": "G3"},
    ])
    summary = R.run(out_dir=tmp_path / "out", recurrence_db=tmp_path / "rec.sqlite", inhouse_vcf=vcf,
                    manual_db=manual, review_paths=[review], progress=lambda *_: None)
    rows = {r["variant"]: r for r in __import__("csv").DictReader(open(tmp_path / "out/variants.tsv"),
                                                                  delimiter="\t")}
    assert set(rows) == {"chr1-100-A-G", "chr2-200-C-T", "chr3-300-GA-G"}
    a, b, c = rows["chr1-100-A-G"], rows["chr2-200-C-T"], rows["chr3-300-GA-G"]
    assert (a["level"], a["old_level"]) == ("2", "1")
    # chr2: carrier 3% → AF ≈ 0.0151; EAS 0.006 → ratio 2.5: penalised at × 2, exempt at × 3; old rule exempt (ClinVar)
    assert b["old_penalised"] == "False" and b["penalised_x2"] == "True" and b["penalised_x3"] == "False"
    assert b["marked_1"] == "1"
    assert c["penalised_x3"] == "True" and c["level"] == "2"
    assert summary["penalised_x2_clinvar_plp"] == 1 and summary["penalised_x3_clinvar_plp"] == 0
    assert "×2 與 ×3 結果不同（1 個）" in (tmp_path / "out/report.md").read_text()
