"""院內常見 marking and ranking penalty (WES recurrence + in-house WGS AF)."""
from pathlib import Path

import pytest

from app.services import inhouse_common, manual_acmg, sample_loader
from app.services.acmg_engine import runner
from app.services.acmg_engine.recurrence import WesRecurrence


@pytest.fixture
def store(tmp_path, monkeypatch):
    db = WesRecurrence(tmp_path / "rec.sqlite")
    common = "chr1-100-A-G"   # 12 of 120 other patients → 10%
    medium = "chr1-200-C-T"   # 7 of 120 → 5.8%
    low = "chr1-300-G-T"      # 3 of 121 → 2.5% (common since 2026-12-05: ≥ 2 %)
    rare = "chr1-400-C-A"     # 2 of 121 → 1.7%
    for i in range(121):
        keys = ["chr2-5-G-A"]
        if i < 12:
            keys.append(common)
        if i < 7:
            keys.append(medium)
        if i < 3:
            keys.append(low)
        if i < 2:
            keys.append(rare)
        db.upsert_sample(f"23WE{i:04d}", f"mrn:{i}", {}, keys)
    db.upsert_sample("24WE9999", "mrn:0", {}, [common])          # same patient as #0: counted once
    monkeypatch.setattr(runner, "shared_recurrence", lambda: db)
    return db


def test_lookup_many_counts_distinct_patients_and_excludes_case(store):
    counts = store.lookup_many({"chr1-100-A-G", "chr1-200-C-T", "chr9-1-A-T"}, exclude_patient="mrn:0")
    assert counts == {"chr1-100-A-G": 11, "chr1-200-C-T": 6}
    assert store.lookup_many({"chr1-100-A-G"}) == {"chr1-100-A-G": 12}


def test_annotate_wes_levels_and_hiding(store):
    variants = {"chr1-100-A-G": {}, "chr1-200-C-T": {}, "chr2-5-G-A": {}, "chr3-1-A-T": {},
                "chr1-300-G-T": {}, "chr1-400-C-A": {}}
    inhouse_common.annotate(variants, sample_id="25WE0001", test_type="WES", mrn="mrn:new")
    assert variants["chr1-100-A-G"]["wes_recurrence"] == {"count": 12, "patients": 121, "fraction": 0.0992}
    assert variants["chr1-100-A-G"]["inhouse_common"]["level"] == 2       # 9.9% ≥ 5% (v10.145)
    assert variants["chr2-5-G-A"]["inhouse_common"]["level"] == 2
    assert variants["chr2-5-G-A"]["inhouse_common"]["hide_wes"] is True
    assert variants["chr1-200-C-T"]["inhouse_common"]["target"] == 8       # 5.8% ≥ 5%
    assert "inhouse_common" not in variants["chr3-1-A-T"]
    assert variants["chr3-1-A-T"]["wes_recurrence"]["count"] == 0
    assert variants["chr1-300-G-T"]["inhouse_common"]["level"] == 1        # 2.5% ≥ 2%
    assert variants["chr1-300-G-T"]["inhouse_common"]["hide_wes"] is True
    assert "inhouse_common" not in variants["chr1-400-C-A"]                # 1.7% < 2%
    # WGS cases ignore the WES table but use the in-house WGS AF (AN ≥ 2000).
    wgs = {"chr1-100-A-G": {"inhouse_af": 0.03, "inhouse_an": 2800},
           "chr1-200-C-T": {"inhouse_af": 0.06, "inhouse_an": 1500},
           "chr2-5-G-A": {"inhouse_af": 0.051, "inhouse_an": 2800},
           "chr4-1-A-G": {"inhouse_af": 0.021, "inhouse_an": 2800},
           "chr4-2-A-G": {"inhouse_af": 0.019, "inhouse_an": 2800}}
    inhouse_common.annotate(wgs, sample_id="25G00001", test_type="WGS")
    assert "wes_recurrence" not in wgs["chr1-100-A-G"]
    assert wgs["chr1-100-A-G"]["inhouse_common"]["level"] == 1
    assert "inhouse_common" not in wgs["chr1-200-C-T"]                     # AN too small
    assert wgs["chr2-5-G-A"]["inhouse_common"]["target"] == 8
    assert wgs["chr2-5-G-A"]["inhouse_common"]["hide_wes"] is False
    assert wgs["chr4-1-A-G"]["inhouse_common"]["level"] == 1               # AF 2.1% ≥ 2%
    assert "inhouse_common" not in wgs["chr4-2-A-G"]


def test_small_wes_table_is_not_used(tmp_path, monkeypatch):
    db = WesRecurrence(tmp_path / "rec.sqlite")
    for i in range(20):
        db.upsert_sample(f"23WE{i:04d}", f"mrn:{i}", {}, ["chr1-1-A-G"])
    monkeypatch.setattr(runner, "shared_recurrence", lambda: db)
    variants = {"chr1-1-A-G": {}}
    inhouse_common.annotate(variants, sample_id="25WE0001", test_type="WES")
    assert variants["chr1-1-A-G"] == {}


def test_penalty_counts_existing_bs1_ba1_and_exemptions():
    base = {"inhouse_common": {"level": 2, "target": 8, "basis": "x"}}
    v = {**base, "inhouse_common": dict(base["inhouse_common"])}
    assert inhouse_common.apply_penalty(v, scope="in_house", score=6, criteria_text="PM2_Supporting,PP3") == -2
    assert v["inhouse_common"]["penalty"] == 8
    v = {"inhouse_common": {"level": 2, "target": 8}}
    assert inhouse_common.apply_penalty(v, scope="in_house", score=-2, criteria_text="BS1,PP3_Moderate") == -6
    assert v["inhouse_common"]["penalty"] == 4
    v = {"inhouse_common": {"level": 1, "target": 4}}
    assert inhouse_common.apply_penalty(v, scope="genebe", score=-8, criteria_text="BA1") == -8
    assert v["inhouse_common"]["penalty"] == 0
    v = {"inhouse_common": {"level": 1, "target": 4}}
    assert inhouse_common.apply_penalty(v, scope="sample", score=7, criteria_text="") == 7
    assert v["inhouse_common"]["exempt"]
    # v10.145: ClinVar ≥2★ P/LP alone no longer exempts
    v = {"inhouse_common": {"level": 1, "target": 4}, "CLNSIG": "Pathogenic", "clinvar_stars": 2}
    assert inhouse_common.apply_penalty(v, scope="in_house", score=7, criteria_text="") == 3
    # gnomAD EAS explains the in-house AF (< 3 ×)
    v = {"inhouse_common": {"level": 2, "target": 8, "inhouse_af": 0.06, "eas_af": 0.03, "explained": True}}
    assert inhouse_common.apply_penalty(v, scope="in_house", score=7, criteria_text="") == 7
    assert "gnomAD 東亞" in v["inhouse_common"]["exempt"]
    v = {"inhouse_common": {"level": 2, "target": 8, "keep": True}}
    assert inhouse_common.apply_penalty(v, scope="in_house", score=7, criteria_text="") == 7
    assert v["inhouse_common"]["exempt"] == "真實致病變異清單"
    v = {"inhouse_common": {"level": 2, "target": 8, "manual": True, "explained": True, "eas_af": 0.1,
                            "inhouse_af": 0.1}}
    assert inhouse_common.apply_penalty(v, scope="in_house", score=7, criteria_text="") == -1


def test_eas_explains_inhouse_frequency():
    assert inhouse_common.explained_by_eas(0.059, 0.02)          # < 3 ×
    assert not inhouse_common.explained_by_eas(0.06, 0.02)       # = 3 ×
    assert not inhouse_common.explained_by_eas(0.03, None)
    assert not inhouse_common.explained_by_eas(0.03, 0.0)
    assert inhouse_common.explained_by_eas(0.03, 0.02, ratio=2)
    assert abs(inhouse_common.carrier_af(0.19) - 0.1) < 1e-9     # 1 − √0.81
    wgs = {"chr1-1-A-G": {"inhouse_af": 0.06, "inhouse_an": 2800, "AF_eas": 0.01, "AF_exome_eas": 0.025},
           "chr1-2-A-G": {"inhouse_af": 0.06, "inhouse_an": 2800, "AF_eas": 0.01}}
    inhouse_common.annotate(wgs, sample_id="25G00001", test_type="WGS")
    assert wgs["chr1-1-A-G"]["inhouse_common"]["explained"] is True       # 0.06 < 3 × 0.025
    assert wgs["chr1-1-A-G"]["inhouse_common"]["eas_af"] == 0.025
    assert wgs["chr1-2-A-G"]["inhouse_common"]["explained"] is False      # 0.06 ≥ 3 × 0.01


@pytest.fixture
def lists(tmp_path, monkeypatch):
    from app.services import inhouse_common_lists
    monkeypatch.setenv("NGS_UI_INHOUSE_COMMON_LISTS", str(tmp_path / "lists.json"))
    return inhouse_common_lists


def test_normalize_key_shortest_form(lists):
    assert lists.normalize_key("1-100-A-G") == "chr1-100-A-G"
    assert lists.normalize_key("chr2-100-CAAT-CAT") == "chr2-100-CA-C"        # common suffix
    assert lists.normalize_key("chr2-100-GCA-GC") == "chr2-101-CA-C"          # suffix, then prefix
    assert lists.normalize_key("chrMT-3-a-t") == "chrM-3-A-T"
    with pytest.raises(ValueError):
        lists.normalize_key("chr1-1-A-A")
    with pytest.raises(ValueError):
        lists.normalize_key("GBA1-abc")


def test_lists_add_move_remove(lists):
    out = lists.add("common", "chr2-100-CAAT-CAT", user="boss", seqs="wes", note="BAM 多數有",
                    gene="G", hgvs="c.1del")
    assert out["key"] == "chr2-100-CA-C" and out["seqs"] == ["wes"]
    assert lists.membership("chr2-100-CA-C", "wes")[0] == "common"
    assert lists.membership("chr2-100-CA-C", "wgs") is None                 # WES only
    lists.add("keep", "chr2-100-CA-C", user="boss", seqs="both")             # WES moves; WGS added
    assert lists.membership("chr2-100-CA-C") == {
        "common": {}, "keep": {"wes": lists.load()["keep"]["wes"]["chr2-100-CA-C"],
                               "wgs": lists.load()["keep"]["wgs"]["chr2-100-CA-C"]}}
    view = lists.view()
    assert not view["lists"]["common"]
    assert view["lists"]["keep"][0]["key"] == "chr2-100-CA-C"
    assert sorted(view["lists"]["keep"][0]["seqs"]) == ["wes", "wgs"]
    assert view["history"][0]["moved_from"] == {"wes": "common"}
    assert view["labels"]["keep"] == "真實致病變異清單"
    lists.remove("keep", "chr2-100-CA-C", user="boss", seqs="wgs")
    assert lists.membership("chr2-100-CA-C", "wgs") is None
    assert lists.membership("chr2-100-CA-C", "wes")[0] == "keep"
    lists.remove("keep", "chr2-100-CA-C", user="boss", seqs="both")
    assert lists.membership("chr2-100-CA-C", "wes") is None
    with pytest.raises(KeyError):
        lists.remove("keep", "chr2-100-CA-C", user="boss", seqs="wes")
    with pytest.raises(ValueError):
        lists.add("other", "chr1-1-A-G", user="boss", seqs="wes")
    with pytest.raises(ValueError):
        lists.add("common", "chr1-1-A-G", user="boss", seqs="")
    assert lists.seq_for("WES") == "wes" and lists.seq_for("TITAN-WGS") == "wgs" and lists.seq_for("WGS") == "wgs"


def test_lists_schema1_file_applies_to_both(lists):
    import json
    lists.path().write_text(json.dumps({"schema": 1, "revision": 3, "history": [],
                                        "common": {"chr1-5-A-G": {"note": "old", "added_by": "boss"}},
                                        "keep": {}}), encoding="utf-8")
    assert lists.membership("chr1-5-A-G", "wes")[0] == "common"
    assert lists.membership("chr1-5-A-G", "wgs")[0] == "common"
    lists.remove("common", "chr1-5-A-G", user="boss", seqs="wgs")            # rewrites as schema 2
    data = json.loads(lists.path().read_text(encoding="utf-8"))
    assert data["schema"] == 2 and "chr1-5-A-G" in data["common"]["wes"] and not data["common"]["wgs"]


def test_manual_lists_in_annotate_and_penalty(lists):
    lists.add("common", "chr3-50-GAT-GT", user="boss", seqs="wgs", note="indel")
    lists.add("keep", "chr3-60-A-G", user="boss", seqs="both")
    lists.add("keep", "chr3-50-GAT-GT", user="boss", seqs="wes")
    variants = {"chr3-50-GAT-GT": {"CLNSIG": "Pathogenic", "clinvar_stars": 3, "AF_eas": 0.2},
                "chr3-60-A-G": {"inhouse_af": 0.06, "inhouse_an": 2800}, "chr3-70-A-G": {}}
    inhouse_common.annotate(variants, sample_id="25G00001", test_type="TITAN-WGS")
    listed = variants["chr3-50-GAT-GT"]
    assert listed["inhouse_common_list"] == "common"
    info = listed["inhouse_common"]
    assert info["level"] == 2 and info["manual"] and info["basis"].startswith("手動院內常見清單（WGS）：indel")
    assert inhouse_common.apply_penalty(listed, scope="in_house", score=10, criteria_text="") == 2
    keep = variants["chr3-60-A-G"]
    assert keep["inhouse_common_list"] == "keep" and keep["inhouse_common"]["keep"]
    assert inhouse_common.apply_penalty(keep, scope="in_house", score=10, criteria_text="") == 10
    assert "inhouse_common" not in variants["chr3-70-A-G"]
    wes = {"chr3-50-GAT-GT": {"CLNSIG": "Pathogenic", "clinvar_stars": 3, "AF_eas": 0.2}}
    inhouse_common.annotate(wes, sample_id="25WE0001", test_type="WES")
    assert wes["chr3-50-GAT-GT"]["inhouse_common_list"] == "keep"          # the WES list differs
    assert "inhouse_common" not in wes["chr3-50-GAT-GT"]


def test_lists_api_admin_only(lists, tmp_path, monkeypatch):
    from fastapi.testclient import TestClient
    from app.main import app
    from app.services import admin_audit, users
    monkeypatch.setattr(users, "_DB_PATH", tmp_path / "users.db")
    monkeypatch.setattr(users, "DATA_ROOT", tmp_path)
    monkeypatch.setattr(admin_audit, "AUDIT_PATH", tmp_path / "audit.jsonl")
    users.create_user("boss", "pw")
    users.update_user(users.get_by_username("boss")["id"], role="admin")
    users.create_user("alice", "pw")
    client = TestClient(app)
    assert client.post("/api/auth/login", json={"username": "alice", "password": "pw"}).status_code == 200
    assert client.get("/api/inhouse-common-lists").status_code == 200
    assert client.post("/api/inhouse-common-lists/common",
                       json={"variant_id": "chr1-1-A-G", "seq": "wes"}).status_code == 403
    client.post("/api/auth/logout")
    assert client.post("/api/auth/login", json={"username": "boss", "password": "pw"}).status_code == 200
    r = client.post("/api/inhouse-common-lists/common", json={"variant_id": "chr1-1-A-G", "seq": "wes", "note": "n"})
    assert r.status_code == 200 and r.json()["lists"]["common"][0]["key"] == "chr1-1-A-G"
    assert client.post("/api/inhouse-common-lists/common", json={"variant_id": "x", "seq": "wes"}).status_code == 400
    assert client.post("/api/inhouse-common-lists/common", json={"variant_id": "chr1-1-A-G"}).status_code == 400
    m = client.get("/api/inhouse-common-lists/membership", params={"variant_id": "1-1-A-G"}).json()
    assert m["key"] == "chr1-1-A-G" and m["common"] == ["wes"] and m["keep"] == []
    assert client.delete("/api/inhouse-common-lists/keep/chr1-1-A-G?seq=wes").status_code == 404
    assert client.delete("/api/inhouse-common-lists/common/chr1-1-A-G?seq=wgs").status_code == 404
    assert client.delete("/api/inhouse-common-lists/common/chr1-1-A-G").status_code == 400
    r = client.delete("/api/inhouse-common-lists/common/chr1-1-A-G?seq=wes")
    assert r.status_code == 200 and not r.json()["lists"]["common"]
    assert "inhouse_common_list_remove" in (tmp_path / "audit.jsonl").read_text()


def test_effective_acmg_ranks_with_penalty_but_keeps_class_and_tier(store, monkeypatch):
    monkeypatch.setattr(manual_acmg, "bulk_current", lambda *a, **k: {})
    monkeypatch.setattr(manual_acmg, "bulk_observed_counts", lambda *a, **k: {})
    variants = {
        "chr2-5-G-A": {"ACMG_classification": "Likely pathogenic", "ACMG_score": 6, "ACMG_criteria": "PM2,PP3",
                       "tier": "1C", "pheno_score": 10},
        "chr3-1-A-T": {"ACMG_classification": "Likely pathogenic", "ACMG_score": 6, "ACMG_criteria": "PM2,PP3",
                       "tier": "1C", "pheno_score": 10},
    }
    categories = {"1A": [], "1B": [], "1C": list(variants), "2": []}
    sample_loader._apply_effective_acmg(variants, categories, sample_id="25WE0001", genome_build="hg38",
                                        meta={"test_type": "WES", "mrn": "new"})
    common, other = variants["chr2-5-G-A"], variants["chr3-1-A-T"]
    assert common["effective_acmg_class"] == "Likely pathogenic" and common["tier"] == "1C"
    assert common["inhouse_common"]["penalty"] == 8
    assert common["total_score"] == manual_acmg.acmg_to_variant_score(-2) + 10
    assert other["total_score"] == manual_acmg.acmg_to_variant_score(6) + 10
    assert categories["1C"] == ["chr3-1-A-T", "chr2-5-G-A"]


def test_marked_causative_elsewhere_is_shown_and_not_penalised(lists, tmp_path, monkeypatch):
    """v10.147: marked 1 in another case → no penalty (2 / C do not count); 院內常見清單 still wins."""
    db = tmp_path / "manual.sqlite"
    monkeypatch.setattr(manual_acmg, "MANUAL_ACMG_DB", db)
    manual_acmg.sync_observations("hg38", "24WE0011", {"chr19-1-C-T": "1", "chr19-2-C-T": "2"},
                                  reviewer_user_id=1, reviewer_username="r")
    manual_acmg.sync_observations("hg38", "25WE0002", {"chr19-1-C-T": "1"},
                                  reviewer_user_id=1, reviewer_username="r")
    manual_acmg.sync_observations("hg38", "25G00001", {"chr19-3-C-T": "1"},     # this case only
                                  reviewer_user_id=1, reviewer_username="r")
    assert manual_acmg.bulk_marked_samples("hg38", ["chr19-1-C-T", "chr19-2-C-T"]) == {
        "chr19-1-C-T": ["24WE0011", "25WE0002"]}
    lists.add("common", "chr19-4-C-T", user="boss", seqs="wgs")
    manual_acmg.sync_observations("hg38", "26WE0001", {"chr19-4-C-T": "1"},
                                  reviewer_user_id=1, reviewer_username="r")
    common = {"inhouse_af": 0.06, "inhouse_an": 2800, "AF_eas": 0.001}
    variants = {f"chr19-{i}-C-T": dict(common) for i in range(1, 5)}
    inhouse_common.annotate(variants, sample_id="25G00001", test_type="WGS")
    one = variants["chr19-1-C-T"]
    assert one["inhouse_common"]["marked_count"] == 2
    assert one["inhouse_common"]["marked"] == ["24WE0011", "25WE0002"]
    assert inhouse_common.apply_penalty(one, scope="in_house", score=6, criteria_text="") == 6
    assert one["inhouse_common"]["exempt"] == "其他個案標為 Causative（2 例）"
    two = variants["chr19-2-C-T"]                                              # status 2 does not count
    assert "marked_count" not in two["inhouse_common"]
    assert inhouse_common.apply_penalty(two, scope="in_house", score=6, criteria_text="") == -2
    own = variants["chr19-3-C-T"]                                              # this case's own mark
    assert "marked_count" not in own["inhouse_common"]
    listed = variants["chr19-4-C-T"]                                           # 院內常見清單 wins
    assert listed["inhouse_common"]["marked_count"] == 1
    assert inhouse_common.apply_penalty(listed, scope="in_house", score=6, criteria_text="") == -2
