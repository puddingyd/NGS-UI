import csv
import gzip
import hashlib
import importlib.util
import json
import sqlite3
from pathlib import Path

import pytest

from app.adapters.snv_tsv import _row_to_variant
from app.services import litvar2_on_demand, litvar2_store, snv_gene_index


SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "annotate_litvar2.py"
REPO_ROOT = Path(__file__).resolve().parents[1]
APP_JS = (REPO_ROOT / "frontend" / "app.js").read_text(encoding="utf-8")
INDEX_HTML = (REPO_ROOT / "frontend" / "index.html").read_text(encoding="utf-8")
SPEC = importlib.util.spec_from_file_location("annotate_litvar2", SCRIPT)
annotate_litvar2 = importlib.util.module_from_spec(SPEC)
assert SPEC and SPEC.loader
SPEC.loader.exec_module(annotate_litvar2)


def _records():
    return [
        {
            "_id": "litvar-123",
            "rsid": "rs123",
            "gene": ["GENE1"],
            "all_hgvs": ["NM_000001.1:c.1A>G", "NP_000001.1:p.Lys1Arg"],
            "pmids": ["9005", "9004", "9003", "9002", "9001", "9000"],
            "pmids_count": 8,
            "data_tax_id": [9606],
        },
        {
            "_id": "litvar-hgvs",
            "gene": ["GENE2"],
            "all_hgvs": ["NM_000002.1:c.2C>T"],
            "pmids": ["8100"],
            "pmids_count": 1,
            "data_tax_id": "9606",
        },
        {
            "_id": "litvar-ambiguous-a",
            "rsid": "rs300",
            "gene": ["GENE3"],
            "all_hgvs": ["NM_000003.1:c.3G>A"],
            "pmids": [],
            "data_tax_id": 9606,
        },
        {
            "_id": "litvar-ambiguous-b",
            "rsid": "rs300",
            "gene": ["GENE3"],
            "all_hgvs": ["NM_000003.2:c.4G>A"],
            "pmids": [],
            "data_tax_id": 9606,
        },
        {
            "_id": "litvar@rs541208827##",
            "rsid": "rs541208827",
            "gene": ["ATP7B"],
            "all_hgvs": ["NP_000044.2:p.V1106I"],
            "pmids": [
                "41454338", "35222532", "36253962", "14966923",
                "17587212", "11111111",
            ],
            "pmids_count": 6,
            "data_tax_id": 9606,
        },
        {
            "_id": "litvar@CA6988741#rs541208827##",
            "rsid": "rs541208827",
            "gene": ["ATP7B"],
            "all_hgvs": ["NP_000044.2:p.Val1106Ile"],
            "pmids": [
                "41454338", "35222532", "36253962", "14966923",
                "17587212", "22222222",
            ],
            "pmids_count": 6,
            "data_tax_id": 9606,
        },
        {
            "_id": "mouse-only",
            "rsid": "rs999",
            "gene": ["MouseGene"],
            "pmids": ["1"],
            "data_tax_id": 10090,
        },
    ]


def _write_bulk(path: Path, records=None, *, json_lines=False) -> Path:
    records = _records() if records is None else records
    with gzip.open(path, "wt", encoding="utf-8") as handle:
        if json_lines:
            for record in records:
                handle.write(json.dumps(record) + "\n")
        else:
            json.dump(records, handle)
    return path


def _build_db(tmp_path: Path) -> tuple[Path, Path]:
    bulk = _write_bulk(tmp_path / "source.json.gz")
    db = tmp_path / "litvar2.sqlite"
    litvar2_store.build_database(
        bulk,
        db,
        dataset_date="2026-07-01",
        source_url="https://example.test/litvar.json.gz",
    )
    return bulk, db


def _write_v1_db(path: Path) -> Path:
    with sqlite3.connect(path) as conn:
        conn.execute("CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT NOT NULL)")
        conn.execute(
            "CREATE TABLE variants (id INTEGER PRIMARY KEY, litvar_id TEXT NOT NULL, "
            "rsid TEXT NOT NULL, primary_gene TEXT NOT NULL, preferred_hgvs TEXT NOT NULL, "
            "pmids_count INTEGER NOT NULL, top_pmids_json TEXT NOT NULL)"
        )
        conn.execute(
            "CREATE TABLE hgvs_aliases (gene TEXT NOT NULL, hgvs TEXT NOT NULL, "
            "variant_id INTEGER NOT NULL)"
        )
        conn.executemany(
            "INSERT INTO meta(key, value) VALUES (?, ?)",
            [
                ("schema_version", "1"),
                ("dataset_date", "2026-07-01"),
                ("source_last_modified", "Wed, 01 Jul 2026 00:00:00 GMT"),
                ("source_sha256", "legacy-sha"),
                ("record_count", "1"),
                ("alias_count", "1"),
            ],
        )
        conn.execute(
            "INSERT INTO variants VALUES (?, ?, ?, ?, ?, ?, ?)",
            (1, "legacy-record", "rs123", "GENE1", "C.1A>G", 8,
             json.dumps(["9005", "9004", "9003", "9002", "9001"])),
        )
        conn.execute(
            "INSERT INTO hgvs_aliases VALUES (?, ?, ?)",
            ("GENE1", "C.1A>G", 1),
        )
    return path


def test_bulk_build_and_lookup_preserves_source_pmid_order(tmp_path):
    _bulk, db = _build_db(tmp_path)

    with litvar2_store.open_readonly(db) as conn:
        hit = litvar2_store.lookup_variant(conn, rsids=["RS123"])
        fallback = litvar2_store.lookup_variant(
            conn,
            genes=["gene2"],
            hgvs_values=["NM_000002.1:c.2C>T"],
        )
        ambiguous = litvar2_store.lookup_variant(
            conn,
            rsids=["rs300"],
        )
        merged = litvar2_store.lookup_variant(conn, rsids=["rs541208827"])
        mouse = litvar2_store.lookup_variant(conn, rsids=["rs999"])

    assert hit["status"] == "hit"
    assert hit["pmids"] == ["9005", "9004", "9003", "9002", "9001"]
    assert hit["pmids_count"] == 8
    assert hit["dataset_date"] == "2026-07-01"
    assert hit["url"].startswith(
        "https://www.ncbi.nlm.nih.gov/research/litvar2/docsum?"
    )
    assert fallback["status"] == "hit"
    assert fallback["match_method"] == "gene_hgvs"
    assert ambiguous["status"] == "ambiguous"
    assert [candidate["litvar_id"] for candidate in ambiguous["candidates"]] == [
        "litvar-ambiguous-a",
        "litvar-ambiguous-b",
    ]
    assert all(candidate["gene"] == "GENE3" for candidate in ambiguous["candidates"])
    assert {
        candidate["hgvs"].upper().split(":")[-1]
        for candidate in ambiguous["candidates"]
    } == {"C.3G>A", "C.4G>A"}
    assert all(
        candidate["url"].startswith("https://www.ncbi.nlm.nih.gov/research/litvar2/docsum?")
        for candidate in ambiguous["candidates"]
    )
    browser_ambiguous = litvar2_on_demand._browser_payload(ambiguous)
    assert [candidate["id"] for candidate in browser_ambiguous["candidates"]] == [
        "litvar-ambiguous-a",
        "litvar-ambiguous-b",
    ]
    assert merged["status"] == "hit"
    assert merged["litvar_id"] == "litvar@CA6988741#rs541208827##"
    assert merged["merged_record_count"] == 2
    assert merged["pmids_count"] == 7
    assert merged["pmids"] == [
        "41454338", "35222532", "36253962", "14966923", "17587212",
    ]
    assert {source["litvar_id"] for source in merged["source_records"]} == {
        "litvar@rs541208827##",
        "litvar@CA6988741#rs541208827##",
    }
    assert mouse["status"] == "no_match"


def test_stream_parser_accepts_json_lines(tmp_path):
    bulk = _write_bulk(tmp_path / "lines.json.gz", json_lines=True)
    assert [row["_id"] for row in litvar2_store.iter_bulk_records(bulk)] == [
        row["_id"] for row in _records()
    ]


def test_v1_database_remains_readable_and_rebuilds_from_local_bulk(tmp_path, monkeypatch):
    bulk = _write_bulk(tmp_path / "litvar2_variants.json.gz")
    db = _write_v1_db(tmp_path / "litvar2.sqlite")
    manifest = tmp_path / "litvar2_manifest.json"
    source_last_modified = "Wed, 01 Jul 2026 00:00:00 GMT"
    manifest.write_text(json.dumps({
        "source_last_modified": source_last_modified,
        "source_content_length": bulk.stat().st_size,
        "source_sha256": hashlib.sha256(bulk.read_bytes()).hexdigest(),
    }), encoding="utf-8")

    assert litvar2_store.database_metadata(db)["schema_version"] == "1"
    with litvar2_store.open_readonly(db) as conn:
        assert litvar2_store.lookup_variant(conn, rsids=["rs123"])["status"] == "hit"

    monkeypatch.setattr(litvar2_store, "_remote_metadata", lambda _url: {
        "source_url": "https://example.test/litvar.json.gz",
        "source_last_modified": source_last_modified,
        "source_content_length": bulk.stat().st_size,
    })
    monkeypatch.setattr(
        litvar2_store,
        "_download",
        lambda *_args, **_kwargs: pytest.fail("schema-only rebuild must not download"),
    )
    result = litvar2_store.update_database(
        directory=tmp_path,
        bulk_path=bulk,
        db_path=db,
        manifest_path=manifest,
        source_url="https://example.test/litvar.json.gz",
    )

    assert result["action"] == "updated"
    assert litvar2_store.database_metadata(db)["schema_version"] == litvar2_store.SCHEMA_VERSION


def test_merged_records_round_trip_through_postprocessing_and_browser_payload(tmp_path):
    _bulk, db = _build_db(tmp_path)
    assert litvar2_store.database_metadata(db)["schema_version"] == litvar2_store.SCHEMA_VERSION
    with litvar2_store.open_readonly(db) as conn:
        result = litvar2_store.lookup_variant(conn, rsids=["rs541208827"])

    annotated = annotate_litvar2._payload(result)
    payload = _row_to_variant({
        "CHROM": "chr13",
        "POS": "51942482",
        "REF": "C",
        "ALT": "T",
        **annotated,
    })["litvar2"]
    browser_payload = litvar2_on_demand._browser_payload(result)

    assert payload["status"] == "hit"
    assert payload["pmid_count"] == 7
    assert payload["merged_record_count"] == 2
    assert len(payload["source_records"]) == 2
    assert browser_payload["merged_record_count"] == 2
    assert len(browser_payload["source_records"]) == 2


def test_legacy_ambiguous_cache_is_refreshed_for_candidate_details(tmp_path):
    cache = tmp_path / "litvar2_on_demand.sqlite"
    db_fingerprint = "db-v1"
    litvar2_on_demand._write_results(
        cache,
        [
            (
                "chr1-1-A-G",
                db_fingerprint,
                "identifiers-a",
                {"status": "ambiguous", "dataset_date": "2026-07-01"},
                "manual",
            ),
            (
                "chr1-2-C-T",
                db_fingerprint,
                "identifiers-b",
                {"status": "no_match", "dataset_date": "2026-07-01"},
                "manual",
            ),
        ],
    )

    cached = litvar2_on_demand._cached_rows(
        cache,
        ["chr1-1-A-G", "chr1-2-C-T"],
        db_fingerprint,
    )

    assert "chr1-1-A-G" not in cached
    assert cached["chr1-2-C-T"]["status"] == "no_match"


def test_failed_rebuild_preserves_live_bulk_and_database(tmp_path):
    source = _write_bulk(tmp_path / "good-source.json.gz")
    live_bulk = tmp_path / "litvar2_variants.json.gz"
    live_db = tmp_path / "litvar2.sqlite"
    manifest = tmp_path / "litvar2_manifest.json"
    litvar2_store.update_database(
        directory=tmp_path,
        bulk_path=live_bulk,
        db_path=live_db,
        manifest_path=manifest,
        local_bulk=source,
        dataset_date="2026-07-01",
    )
    old_bulk_hash = hashlib.sha256(live_bulk.read_bytes()).hexdigest()

    broken = tmp_path / "broken.json.gz"
    with gzip.open(broken, "wt", encoding="utf-8") as handle:
        handle.write("[{")
    with pytest.raises(litvar2_store.LitVar2Error):
        litvar2_store.update_database(
            directory=tmp_path,
            bulk_path=live_bulk,
            db_path=live_db,
            manifest_path=manifest,
            local_bulk=broken,
            dataset_date="2026-08-01",
            force=True,
        )

    assert hashlib.sha256(live_bulk.read_bytes()).hexdigest() == old_bulk_hash
    assert litvar2_store.database_metadata(live_db)["dataset_date"] == "2026-07-01"


def test_postprocessing_only_annotates_review_candidates(tmp_path, monkeypatch):
    _bulk, db = _build_db(tmp_path)
    tsv = tmp_path / "working.tsv"
    fields = [
        "CHROM", "POS", "REF", "ALT", "GENE", "TRANSCRIPT", "HGVS_C",
        "HGVS_P", "CONSEQUENCE", "RS_ID", "DP_DV", "GNOMAD_G_AF",
        "CLINVAR_SIG", "ACMG_CRITERIA",
    ]
    rows = [
        {
            "CHROM": "chr1", "POS": "100", "REF": "A", "ALT": "G",
            "GENE": "GENE1", "TRANSCRIPT": "ENST1", "HGVS_C": "c.1A>G",
            "HGVS_P": "p.Lys1Arg", "CONSEQUENCE": "missense_variant",
            "RS_ID": "rs123", "DP_DV": "30", "GNOMAD_G_AF": "0.0001",
            "CLINVAR_SIG": "", "ACMG_CRITERIA": "",
        },
        {
            "CHROM": "chr1", "POS": "100", "REF": "A", "ALT": "G",
            "GENE": "GENE1", "TRANSCRIPT": "ENST2", "HGVS_C": "c.1A>G",
            "HGVS_P": "p.Lys1Arg", "CONSEQUENCE": "missense_variant",
            "RS_ID": "rs123", "DP_DV": "30", "GNOMAD_G_AF": "0.0001",
            "CLINVAR_SIG": "", "ACMG_CRITERIA": "",
        },
        {
            "CHROM": "chr2", "POS": "200", "REF": "C", "ALT": "T",
            "GENE": "GENE2", "TRANSCRIPT": "ENST3", "HGVS_C": "c.2C>T",
            "HGVS_P": "", "CONSEQUENCE": "missense_variant",
            "RS_ID": "", "DP_DV": "10", "GNOMAD_G_AF": "0.0001",
            "CLINVAR_SIG": "", "ACMG_CRITERIA": "",
        },
    ]
    with tsv.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    monkeypatch.setattr(annotate_litvar2.snv_review, "load_candidate_bed", lambda: None)

    marker = tmp_path / "sample.litvar2_annotation.json"
    stats = annotate_litvar2.annotate_tsv(
        tsv,
        db,
        test_type="WES",
        marker_path=marker,
    )
    with tsv.open(encoding="utf-8", newline="") as handle:
        annotated = list(csv.DictReader(handle, delimiter="\t"))

    assert stats["candidate_variants"] == 1
    assert stats["hit"] == 1
    assert annotated[0]["LITVAR2_STATUS"] == "hit"
    assert annotated[1]["LITVAR2_ID"] == annotated[0]["LITVAR2_ID"]
    assert annotated[2]["LITVAR2_STATUS"] == ""
    payload = _row_to_variant(annotated[0])["litvar2"]
    assert payload["pmids"] == ["9005", "9004", "9003", "9002", "9001"]
    assert payload["url"].startswith("https://www.ncbi.nlm.nih.gov/research/litvar2/")
    marker_payload = json.loads(marker.read_text(encoding="utf-8"))
    assert marker_payload["status"] == "complete"
    assert marker_payload["scope"] == "review_candidates"
    assert marker_payload["dataset_date"] == "2026-07-01"
    assert marker_payload["candidate_variants"] == 1


def test_litvar2_candidates_include_weekly_clinvar_review_rescue(tmp_path, monkeypatch):
    tsv = tmp_path / "working.tsv"
    fields = [
        "CHROM", "POS", "REF", "ALT", "GENE", "HGVS_C", "RS_ID",
        "GNOMAD_G_AF", "DP", "CLINVAR_SIG", "CLINVAR_CHANGE",
    ]
    rows = [
        ["chr1", "10", "A", "G", "G1", "c.1A>G", "rs1", "0.2", "30", "", "UP_TO_PLP"],
        ["chr1", "20", "C", "T", "G2", "c.2C>T", "rs2", "0.2", "10", "", "UP_TO_PLP"],
    ]
    with tsv.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        writer.writerows(rows)
    monkeypatch.setattr(annotate_litvar2.snv_review, "load_candidate_bed", lambda: None)

    groups, candidate_rows = annotate_litvar2._candidate_groups(
        tsv,
        test_type="WES",
    )

    assert candidate_rows == 1
    assert set(groups) == {("1", "10", "A", "G")}


def test_postprocessing_round_trips_all_ambiguous_candidates(tmp_path, monkeypatch):
    _bulk, db = _build_db(tmp_path)
    tsv = tmp_path / "ambiguous.tsv"
    fields = [
        "CHROM", "POS", "REF", "ALT", "GENE", "TRANSCRIPT", "HGVS_C",
        "HGVS_P", "CONSEQUENCE", "RS_ID", "DP_DV", "GNOMAD_G_AF",
        "CLINVAR_SIG", "ACMG_CRITERIA",
    ]
    with tsv.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerow({
            "CHROM": "chr3", "POS": "300", "REF": "G", "ALT": "A",
            "GENE": "GENE3", "TRANSCRIPT": "ENST3", "HGVS_C": "",
            "HGVS_P": "", "CONSEQUENCE": "missense_variant", "RS_ID": "rs300",
            "DP_DV": "30", "GNOMAD_G_AF": "0.0001", "CLINVAR_SIG": "",
            "ACMG_CRITERIA": "",
        })
    monkeypatch.setattr(annotate_litvar2.snv_review, "load_candidate_bed", lambda: None)

    # rs300 has two allele records and the row has no HGVS to choose between them.
    stats = annotate_litvar2.annotate_tsv(tsv, db, test_type="WES")
    with tsv.open(encoding="utf-8", newline="") as handle:
        row = next(csv.DictReader(handle, delimiter="\t"))

    assert stats["ambiguous"] == 1
    assert row["LITVAR2_STATUS"] == "ambiguous"
    raw_candidates = json.loads(row["LITVAR2_CANDIDATES_JSON"])
    assert len(raw_candidates) == 2
    payload = _row_to_variant(row)["litvar2"]
    assert [candidate["id"] for candidate in payload["candidates"]] == [
        "litvar-ambiguous-a",
        "litvar-ambiguous-b",
    ]


def test_on_demand_lookup_uses_marker_and_versioned_sample_cache(tmp_path, monkeypatch):
    bulk, db = _build_db(tmp_path)
    raw_tsv = tmp_path / "sample.snv_indel.acmg.tsv"
    index_path = tmp_path / "sample.snv_gene_index.sqlite"
    marker_path = tmp_path / "sample.litvar2_annotation.json"
    cache_path = tmp_path / "sample.litvar2_on_demand.sqlite"
    fields = ["CHROM", "POS", "REF", "ALT", "GENE", "HGNC_ID", "RS_ID", "HGVS_C", "HGVS_P"]
    with raw_tsv.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerow({
            "CHROM": "chr1", "POS": "100", "REF": "A", "ALT": "G",
            "GENE": "GENE1", "HGNC_ID": "", "RS_ID": "rs123",
            "HGVS_C": "NM_000001.1:c.1A>G", "HGVS_P": "NP_000001.1:p.Lys1Arg",
        })
    snv_gene_index.build_index(raw_tsv, index_path)
    marker_path.write_text(json.dumps({
        "schema_version": 1,
        "status": "complete",
        "scope": "review_candidates",
        "dataset_date": "2026-07-01",
    }), encoding="utf-8")

    monkeypatch.setattr(litvar2_store, "LITVAR2_DB", db)
    monkeypatch.setattr(litvar2_on_demand.sample_layout, "snv_raw_tsv", lambda _sid: raw_tsv)
    monkeypatch.setattr(litvar2_on_demand.sample_layout, "review_tsv", lambda _sid: raw_tsv)
    monkeypatch.setattr(
        litvar2_on_demand.sample_layout,
        "snv_gene_index_path",
        lambda _sid: index_path,
    )
    monkeypatch.setattr(
        litvar2_on_demand.sample_layout,
        "litvar2_marker_path",
        lambda _sid, for_write=False: marker_path,
    )
    monkeypatch.setattr(
        litvar2_on_demand.sample_layout,
        "litvar2_on_demand_path",
        lambda _sid, for_write=False: cache_path,
    )

    first = litvar2_on_demand.lookup_variants(
        "sample",
        ["chr1-100-A-G"],
        trigger="gene_search",
    )
    assert first["eligible"] is True
    assert first["queried"] == 1
    assert first["results"]["chr1-100-A-G"]["status"] == "hit"
    assert first["results"]["chr1-100-A-G"]["dataset_date"] == "2026-07-01"
    assert cache_path.is_file()

    def fail_if_queried(*_args, **_kwargs):
        raise AssertionError("current-version cache should avoid a second DB lookup")

    real_lookup = litvar2_store.lookup_variant
    monkeypatch.setattr(litvar2_store, "lookup_variant", fail_if_queried)
    second = litvar2_on_demand.lookup_variants(
        "sample",
        ["chr1-100-A-G"],
        trigger="gene_search",
    )
    assert second["cached"] == 1
    variants = {"chr1-100-A-G": {"litvar2": {}}}
    assert litvar2_on_demand.apply_cached(variants, "sample") == 1
    assert variants["chr1-100-A-G"]["litvar2"]["pmid_count"] == 8

    next_db = tmp_path / "litvar2-next.sqlite"
    litvar2_store.build_database(
        bulk,
        next_db,
        dataset_date="2026-08-01",
        source_url="https://example.test/litvar.json.gz",
    )
    monkeypatch.setattr(litvar2_store, "LITVAR2_DB", next_db)
    monkeypatch.setattr(litvar2_store, "lookup_variant", real_lookup)
    assert litvar2_on_demand.apply_cached(variants, "sample") == 0
    refreshed = litvar2_on_demand.lookup_variants(
        "sample", ["chr1-100-A-G"], trigger="gene_search",
    )
    assert refreshed["cached"] == 0
    assert refreshed["queried"] == 1
    assert refreshed["results"]["chr1-100-A-G"]["dataset_date"] == "2026-08-01"


def test_manual_on_demand_lookup_is_allowed_without_postprocessing_marker(tmp_path, monkeypatch):
    _bulk, db = _build_db(tmp_path)
    raw_tsv = tmp_path / "sample.tsv"
    raw_tsv.write_text(
        "CHROM\tPOS\tREF\tALT\tGENE\tHGNC_ID\tRS_ID\tHGVS_C\tHGVS_P\n"
        "chr1\t100\tA\tG\tGENE1\t\trs123\tNM_000001.1:c.1A>G\tNP_000001.1:p.Lys1Arg\n",
        encoding="utf-8",
    )
    index_path = snv_gene_index.build_index(raw_tsv, tmp_path / "index.sqlite")
    missing_marker = tmp_path / "missing-marker.json"
    cache_path = tmp_path / "cache.sqlite"
    monkeypatch.setattr(litvar2_store, "LITVAR2_DB", db)
    monkeypatch.setattr(litvar2_on_demand.sample_layout, "snv_raw_tsv", lambda _sid: raw_tsv)
    monkeypatch.setattr(litvar2_on_demand.sample_layout, "review_tsv", lambda _sid: raw_tsv)
    monkeypatch.setattr(litvar2_on_demand.sample_layout, "snv_gene_index_path", lambda _sid: index_path)
    monkeypatch.setattr(
        litvar2_on_demand.sample_layout,
        "litvar2_marker_path",
        lambda _sid, for_write=False: missing_marker,
    )
    monkeypatch.setattr(
        litvar2_on_demand.sample_layout,
        "litvar2_on_demand_path",
        lambda _sid, for_write=False: cache_path,
    )

    automatic = litvar2_on_demand.lookup_variants(
        "sample", ["chr1-100-A-G"], trigger="gene_search",
    )
    assert automatic["eligible"] is False
    assert not cache_path.exists()
    manual = litvar2_on_demand.lookup_variants(
        "sample", ["chr1-100-A-G"], trigger="manual", force=True,
    )
    assert manual["results"]["chr1-100-A-G"]["status"] == "hit"
    assert cache_path.is_file()


def test_adapter_rejects_untrusted_litvar_url():
    payload = _row_to_variant({
        "CHROM": "chr1",
        "POS": "1",
        "REF": "A",
        "ALT": "G",
        "LITVAR2_URL": "https://example.com/not-litvar",
        "LITVAR2_PMIDS_TOP5": "123,456",
        "LITVAR2_PMID_COUNT": "2",
    })["litvar2"]
    assert payload["url"] == ""
    assert payload["pmids"] == ["123", "456"]


def test_adapter_preserves_safe_ambiguous_candidates():
    candidates = [
        {
            "litvar_id": "candidate-a",
            "rsid": "rs300",
            "gene": "GENE3",
            "hgvs": "c.3G>A",
            "pmids_count": 7,
            "pmids": ["101", "102", "103", "104", "105"],
            "url": "https://www.ncbi.nlm.nih.gov/research/litvar2/docsum?variant=candidate-a",
        },
        {
            "litvar_id": "candidate-b",
            "rsid": "",
            "gene": "GENE3",
            "hgvs": "c.3G>A",
            "pmids_count": 1,
            "pmids": ["201"],
            "url": "https://www.ncbi.nlm.nih.gov/research/litvar2/docsum?variant=candidate-b",
        },
    ]
    payload = _row_to_variant({
        "CHROM": "chr3",
        "POS": "3",
        "REF": "G",
        "ALT": "A",
        "LITVAR2_STATUS": "ambiguous",
        "LITVAR2_DATASET_DATE": "2026-08-01",
        "LITVAR2_CANDIDATES_JSON": json.dumps(candidates),
    })["litvar2"]
    assert payload["status"] == "ambiguous"
    assert [candidate["id"] for candidate in payload["candidates"]] == [
        "candidate-a",
        "candidate-b",
    ]
    assert payload["candidates"][0]["pmids"] == ["101", "102", "103", "104", "105"]
    assert payload["candidates"][0]["pmid_count"] == 7


def test_frontend_places_litvar_below_acmg_with_required_links():
    card = APP_JS[
        APP_JS.index("function renderVariantCard"):
        APP_JS.index("// ---- helpers used by renderVariantCard")
    ]
    assert card.index('class="k">ACMG') < card.index("${renderLitvar2(v, id)}")
    renderer = APP_JS[
        APP_JS.index("function _litvar2TitleHtml"):
        APP_JS.index("// ---------- Render: sample header")
    ]
    assert "https://pubmed.ncbi.nlm.nih.gov/" in renderer
    assert "and ${remaining} others" in renderer
    assert "litvar2-title-link" not in renderer
    assert "litvar2-external-link" in renderer
    assert "EXTERNAL_LINK_ICON_SVG" in renderer
    assert "LITVAR2_REFRESH_ICON_SVG" in renderer
    assert "litvar2-refresh-btn" in renderer
    assert "litvar2-ambiguous-details" in renderer
    assert "Ambiguous match (${candidates.length} variants)" in renderer
    assert "Ambiguous match（請按重新整理取得候選明細）" in renderer
    assert "Merged from ${mergedCount} LitVar2 records" in renderer
    assert "litvar2-merged-sources" in renderer
    assert "litvar2-candidate-link" in renderer
    assert "_litvar2PmidsHtml(candidate, url)" in renderer
    assert 'const externalUrl = url || LITVAR2_HOME_URL' in renderer
    assert '"在 LitVar2 開啟此 variant" : "開啟 LitVar2 首頁"' in renderer
    assert 'LITVAR2_HOME_URL = "https://www.ncbi.nlm.nih.gov/research/litvar2/"' in APP_JS
    assert 'let value = "NA (請重跑三級)"' in renderer
    assert 'data.status === "no_match"' in renderer
    assert 'value = "No reference"' in renderer


def test_sidebar_navigation_jumps_without_smooth_scrolling():
    sidebar = APP_JS[
        APP_JS.index("// Sidebar nav:"):
        APP_JS.index("function _setSidebarToggleAria")
    ]
    assert 'target.scrollIntoView({ block: "start" })' in sidebar
    assert 'behavior: "smooth"' not in sidebar


def test_manual_update_moved_to_reference_panel():
    # v10.144: the button lives in the home 資料庫版本 panel, not the 三級 modal.
    assert 'id="dragen-litvar2-update-btn"' not in INDEX_HTML
    assert 'id="dragen-litvar2-status"' not in INDEX_HTML
    head = INDEX_HTML[INDEX_HTML.index('class="references-head"'):]
    assert head.index('id="litvar2-update-status"') < head.index('</div>')
    assert 'r.action === "litvar2_update"' in APP_JS
    assert 'id="btn-litvar2-update"' in APP_JS
    from app.services import reference_versions
    assert reference_versions._litvar2_item()["action"] == "litvar2_update"


# ---------------------------------------------------------------------------
# Matching rules (schema 3): records shaped like the real LitVar2 bulk.


def _real_shaped_records():
    return [
        # TP53 c.916C>T (p.R306X); its text-mined aliases include c.799C>T.
        {
            "_id": "litvar@rs121913344##", "rsid": "rs121913344", "gene": ["TP53"],
            "hgvs": "c.916C>T", "hgvs_prot": "p.R306X", "name": "p.R306X",
            "all_hgvs": ["120|p.R306X", "40|c.916C>T", "5|c.799C>T"],
            "pmids": ["300", "301"], "pmids_count": 258,
        },
        {
            "_id": "litvar@CA495#rs121913344##", "rsid": "rs121913344", "gene": ["TP53"],
            "clingen_id": "CA495", "hgvs": "c.916C>T", "hgvs_prot": "p.R306X",
            "data_species_id": 9606, "pmids": ["300", "302"], "pmids_count": 3,
        },
        # TP53 c.799C>T (p.R267W)
        {
            "_id": "litvar@rs55832599##", "rsid": "rs55832599", "gene": ["TP53"],
            "hgvs": "c.799C>T", "hgvs_prot": "p.R267W", "name": "p.R267W",
            "all_hgvs": ["27|c.799C>T"], "pmids": ["400"], "pmids_count": 171,
        },
        # BRAF rs113488022: umbrella plus three alleles.
        {
            "_id": "litvar@rs113488022##", "rsid": "rs113488022", "gene": ["BRAF"],
            "hgvs": "c.1799T>A", "hgvs_prot": "p.V600E", "name": "p.V600E",
            "clingen_ids": ["CA16602736", "CA123643", "CA281998"],
            "pmids": ["500", "501", "502"], "pmids_count": 32443,
        },
        {
            "_id": "litvar@CA123643#rs113488022##", "rsid": "rs113488022",
            "gene": ["BRAF"], "clingen_id": "CA123643", "hgvs": "c.1799T>A",
            "hgvs_prot": "p.V600E", "name": "p.V600E", "data_species_id": 9606,
            "pmids": ["500"], "pmids_count": 31623,
        },
        {
            "_id": "litvar@CA281998#rs113488022##", "rsid": "rs113488022",
            "gene": ["BRAF"], "clingen_id": "CA281998", "hgvs": "c.1799T>G",
            "hgvs_prot": "p.V600G", "name": "p.V600G", "data_species_id": 9606,
            "pmids": ["501"], "pmids_count": 100,
        },
        {
            "_id": "litvar@CA16602736#rs113488022##", "rsid": "rs113488022",
            "gene": ["BRAF"], "clingen_id": "CA16602736", "hgvs": "",
            "hgvs_prot": "p.V600A", "name": "p.V600A", "data_species_id": 9606,
            "all_hgvs": ["9|c.1799T>C"], "pmids": ["502"], "pmids_count": 41,
        },
        # rsID-less record of another allele at an rs site (TP53 p.R175P).
        {
            "_id": "litvar@CA251#rs28934578##", "rsid": "rs28934578", "gene": ["TP53"],
            "clingen_id": "CA251", "hgvs": "c.524G>A", "hgvs_prot": "p.R175H",
            "data_species_id": 9606, "pmids": ["600"], "pmids_count": 2631,
        },
        {
            "_id": "litvar@CA252#rs28934578##", "rsid": "rs28934578", "gene": ["TP53"],
            "clingen_id": "CA252", "hgvs": "c.524G>T", "hgvs_prot": "p.R175L",
            "data_species_id": 9606, "pmids": ["601"], "pmids_count": 50,
        },
        {
            "_id": "litvar@#7157#p.R175P", "gene": ["TP53"], "hgvs_prot": "p.R175P",
            "name": "p.R175P", "pmids": ["602"], "pmids_count": 10,
        },
        # Only a synonym names the variant.
        {
            "_id": "litvar@#1#p.G12S", "gene": ["GENE9"], "hgvs_prot": "p.G12S",
            "name": "p.G12S", "synonyms": ["c.34G>A"], "pmids": ["700"],
            "pmids_count": 2,
        },
    ]


def _real_db(tmp_path):
    bulk = _write_bulk(tmp_path / "real.json.gz", _real_shaped_records())
    db = tmp_path / "real.sqlite"
    litvar2_store.build_database(bulk, db, dataset_date="2026-12-01")
    return db


def _lookup(db, rsids=(), pairs=()):
    with litvar2_store.open_readonly(db) as conn:
        return litvar2_store.lookup_variant(conn, rsids=list(rsids), pairs=list(pairs))


def test_gene_hgvs_lookup_does_not_merge_other_rsids(tmp_path):
    db = _real_db(tmp_path)
    tp53 = [("TP53", "ENST00000269305.9:c.799C>T"), ("TP53", "ENSP00000269305.4:p.Arg267Trp")]
    for rsids in ([], ["rs55832599"]):
        result = _lookup(db, rsids, tp53)
        assert result["status"] == "hit"
        assert result["rsid"] == "rs55832599"
        assert "p.R267W" in result["name"]
        assert result["match_note"] == ""
    result = _lookup(db, [], [("TP53", "c.916C>T"), ("TP53", "p.Arg306Ter")])
    assert result["rsid"] == "rs121913344"
    assert result["merged_record_count"] == 2


def test_rsid_lookup_picks_the_allele_named_by_hgvs(tmp_path):
    db = _real_db(tmp_path)
    expected = {
        ("c.1799T>A", "p.Val600Glu"): "litvar@CA123643#rs113488022##",
        ("c.1799T>G", "p.Val600Gly"): "litvar@CA281998#rs113488022##",
        ("c.1799T>C", "p.Val600Ala"): "litvar@CA16602736#rs113488022##",
    }
    for (hgvs_c, hgvs_p), litvar_id in expected.items():
        result = _lookup(db, ["rs113488022"], [("BRAF", hgvs_c), ("BRAF", hgvs_p)])
        assert result["status"] == "hit"
        assert result["litvar_id"] == litvar_id
        assert result["merged_record_count"] == 1
    assert _lookup(db, ["rs113488022"])["status"] == "ambiguous"


def test_other_allele_at_rs_site_falls_back_to_gene_hgvs(tmp_path):
    db = _real_db(tmp_path)
    result = _lookup(db, ["rs28934578"], [("TP53", "c.524G>C"), ("TP53", "p.Arg175Pro")])
    assert result["status"] == "hit"
    assert result["litvar_id"] == "litvar@#7157#p.R175P"
    assert result["match_method"] == "gene_hgvs"


def test_synonym_only_match_is_flagged(tmp_path):
    db = _real_db(tmp_path)
    result = _lookup(db, [], [("GENE9", "c.34G>A")])
    assert result["status"] == "hit"
    assert result["match_note"] == litvar2_store.NOTE_SYNONYM
    assert _lookup(db, [], [("GENE9", "p.Gly12Ser")])["match_note"] == ""


def test_query_identifiers_prefer_mane_rows_and_pair_gene_with_hgvs():
    rows = [
        {"RS_ID": "rs1", "GENE": "AAA", "TRANSCRIPT_TYPE": "MANE_SELECT",
         "HGVS_C": "ENST1:c.10A>G", "HGVS_P": "ENSP1:p.Lys4Arg"},
        {"RS_ID": "rs1&rs2", "GENE": "AAA", "TRANSCRIPT_TYPE": "OTHER",
         "HGVS_C": "ENST2:c.50A>G", "HGVS_P": "ENSP2:p.Lys17Arg"},
        {"RS_ID": "", "GENE": "BBB-AS1", "TRANSCRIPT_TYPE": "OTHER",
         "HGVS_C": "ENST3:n.5A>G", "HGVS_P": ""},
    ]
    ids = litvar2_store.query_identifiers(rows)
    assert ids["rsids"] == ["rs1", "rs2"]
    assert ids["pairs"] == [("AAA", "ENST1:c.10A>G"), ("AAA", "ENSP1:p.Lys4Arg")]

    synonymous = [{"RS_ID": "", "GENE": "CCC", "TRANSCRIPT_TYPE": "CANONICAL",
                   "HGVS_C": "c.6C>T", "HGVS_P": "p.Ala2="}]
    assert litvar2_store.query_identifiers(synonymous)["pairs"] == [("CCC", "c.6C>T")]


def test_matched_name_and_note_reach_the_card_payload(tmp_path, monkeypatch):
    db = _real_db(tmp_path)
    tsv = tmp_path / "card.tsv"
    fields = ["CHROM", "POS", "REF", "ALT", "GENE", "TRANSCRIPT_TYPE", "HGVS_C",
              "HGVS_P", "CONSEQUENCE", "RS_ID", "DP_DV", "GNOMAD_G_AF",
              "CLINVAR_SIG", "ACMG_CRITERIA"]
    with tsv.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerow({
            "CHROM": "chr17", "POS": "7673776", "REF": "G", "ALT": "A",
            "GENE": "TP53", "TRANSCRIPT_TYPE": "MANE_SELECT",
            "HGVS_C": "ENST00000269305.9:c.799C>T",
            "HGVS_P": "ENSP00000269305.4:p.Arg267Trp",
            "CONSEQUENCE": "missense_variant", "RS_ID": "", "DP_DV": "30",
            "GNOMAD_G_AF": "", "CLINVAR_SIG": "", "ACMG_CRITERIA": "",
        })
    monkeypatch.setattr(annotate_litvar2.snv_review, "load_candidate_bed", lambda: None)
    annotate_litvar2.annotate_tsv(tsv, db, test_type="WES")
    with tsv.open(encoding="utf-8", newline="") as handle:
        row = next(csv.DictReader(handle, delimiter="\t"))
    assert row["LITVAR2_RSID"] == "rs55832599"
    payload = _row_to_variant(row)["litvar2"]
    assert payload["gene"] == "TP53"
    assert payload["name"] == "c.799C>T; p.R267W"
    assert payload["match_note"] == ""
    assert "_litvar2MatchedNameHtml" in APP_JS


BACKFILL = REPO_ROOT / "scripts" / "backfill_litvar2.py"


def _load_backfill():
    import sys
    sys.path.insert(0, str(REPO_ROOT / "scripts"))
    spec = importlib.util.spec_from_file_location("backfill_litvar2", BACKFILL)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_backfill_replaces_litvar2_in_overlay_and_review(tmp_path, monkeypatch):
    from app.services import snv_overlay, snv_review

    backfill = _load_backfill()
    monkeypatch.setattr(snv_review, "load_candidate_bed", lambda path=None: None)
    db = _real_db(tmp_path)
    header = ["CHROM", "POS", "REF", "ALT", "GENE", "TRANSCRIPT", "HGVS_C", "HGVS_P",
              "CONSEQUENCE", "RS_ID", "TRANSCRIPT_TYPE", "CALLERS", "ZYGOSITY",
              "GNOMAD_G_AF", "CLINVAR_SIG", "DP"]
    base = {"CHROM": "chr17", "POS": "7673776", "REF": "G", "ALT": "A", "GENE": "TP53",
            "CONSEQUENCE": "missense_variant", "RS_ID": "rs55832599",
            "CALLERS": "DV", "ZYGOSITY": "het", "GNOMAD_G_AF": "",
            "CLINVAR_SIG": "Pathogenic", "DP": "40"}
    rows = [
        {**base, "TRANSCRIPT": "ENST00000269305.9", "TRANSCRIPT_TYPE": "MANE_SELECT",
         "HGVS_C": "ENST00000269305.9:c.799C>T", "HGVS_P": "ENSP00000269305.4:p.Arg267Trp"},
        {**base, "TRANSCRIPT": "ENST00000999999.1", "TRANSCRIPT_TYPE": "",
         "HGVS_C": "ENST00000999999.1:c.916C>T", "HGVS_P": ""},
    ]
    raw = tmp_path / "S1.snv_indel.acmg.tsv"
    with raw.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=header, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    # Old post-processing result: wrong rs, plus another annotation to keep.
    stale = {"LITVAR2_STATUS": "hit", "LITVAR2_ID": "litvar@rs121913344##",
             "LITVAR2_RSID": "rs121913344", "GENEBE_ACMG_CLASS": "Pathogenic"}
    annotated = tmp_path / "working.tsv"
    fields = header + list(stale)
    with annotated.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t",
                                lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows({**row, **stale} for row in rows)
    overlay = tmp_path / "S1.snv_annotations.sqlite"
    snv_overlay.build_overlay(raw, annotated, overlay)

    groups, candidate_rows = backfill._raw_groups(raw, overlay, "WES")
    assert candidate_rows == 2 and len(groups) == 1
    shared = annotate_litvar2.SharedLookup(db)
    try:
        results, counts = backfill.lookup_all(groups, shared)
    finally:
        shared.close()
    assert counts["hit"] == 1
    changed, examples = backfill.summarize_changes(
        backfill.old_litvar2_by_variant(overlay), results)
    assert changed == 1
    assert "rs121913344" in examples[0] and "rs55832599" in examples[0]

    assert backfill.update_overlay(raw, overlay, results) == 2
    assert snv_overlay.is_current(raw, overlay)
    with snv_overlay.OverlayReader(raw, overlay) as reader:
        merged = reader.apply_many(rows)
    for row in merged:
        assert row["LITVAR2_RSID"] == "rs55832599"
        assert "p.R267W" in row["LITVAR2_NAME"]
        assert row["GENEBE_ACMG_CLASS"] == "Pathogenic"
        assert "LITVAR2_GENE" in reader.fields

    review = tmp_path / "S1.snv_indel.review.tsv"
    with review.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t",
                                lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows({**row, **stale} for row in rows)
    assert backfill.patch_tsv_columns(review, results.get) == 2
    with review.open(encoding="utf-8", newline="") as handle:
        patched = list(csv.DictReader(handle, delimiter="\t"))
    assert all(row["LITVAR2_RSID"] == "rs55832599" for row in patched)
    assert all(row["GENEBE_ACMG_CLASS"] == "Pathogenic" for row in patched)
