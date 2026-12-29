#!/usr/bin/env python3
"""Annotate review-filtered SNV/Indel rows from the local LitVar2 SQLite.

The complete pipeline TSV remains immutable. ``run_stopgaps.sh`` invokes this
script on its disposable working copy after MANE mapping and before the sparse
overlay is built. Candidates use the exact same WES/WGS filter as
``snv_indel.review.tsv``; transcript rows for one genomic variant are queried
once and receive the same literature payload.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import re
import sys
import tempfile
from datetime import datetime, timezone
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "backend"))

from app.config import LITVAR2_DB  # noqa: E402
from app.services import litvar2_store, snv_review  # noqa: E402


OUT_FIELDS = (
    "LITVAR2_ID",
    "LITVAR2_RSID",
    "LITVAR2_PMID_COUNT",
    "LITVAR2_PMIDS_TOP5",
    "LITVAR2_DATASET_DATE",
    "LITVAR2_MATCH_METHOD",
    "LITVAR2_STATUS",
    "LITVAR2_URL",
    "LITVAR2_SOURCES_JSON",
    "LITVAR2_CANDIDATES_JSON",
    "LITVAR2_GENE",
    "LITVAR2_NAME",
    "LITVAR2_MATCH_NOTE",
)


def _variant_key(row: dict[str, str]) -> tuple[str, str, str, str]:
    chrom = str(row.get("CHROM") or "").strip()
    if chrom.lower().startswith("chr"):
        chrom = chrom[3:]
    return (
        chrom.upper(),
        str(row.get("POS") or "").strip(),
        str(row.get("REF") or "").strip().upper(),
        str(row.get("ALT") or "").strip().upper(),
    )


_QUERY_FIELDS = ("RS_ID", "GENE", "TRANSCRIPT_TYPE", "HGVS_C", "HGVS_P")


def _candidate_groups(
    tsv: Path,
    *,
    test_type: str,
) -> tuple[dict[tuple[str, str, str, str], dict[str, list]], int]:
    """Query identifiers per review-retained variant.

    Only the fields used for the query are kept per transcript row; the
    identifiers are built by ``litvar2_store.query_identifiers`` (MANE rows,
    gene paired with its own HGVS, synonymous p. skipped)."""
    bed = snv_review.load_candidate_bed()
    with tsv.open("r", encoding="utf-8", newline="") as handle:
        return groups_from_rows(
            csv.DictReader(handle, delimiter="\t"),
            test_type=test_type,
            bed=bed,
        )


def groups_from_rows(
    rows,
    *,
    test_type: str,
    bed,
    clinically_changed=None,
) -> tuple[dict[tuple[str, str, str, str], dict[str, list]], int]:
    """Same as ``_candidate_groups`` for any row iterable.

    ``clinically_changed(row)`` is passed to ``is_review_retained`` when the
    rows are raw pipeline rows whose CLINVAR_CHANGE lives in the overlay."""
    rows_by_key: dict[tuple[str, str, str, str], list[dict[str, str]]] = {}
    candidate_rows = 0
    for row in rows:
        if not snv_review.is_review_retained(
            row,
            test_type=test_type,
            bed=bed,
            clinically_changed=(
                clinically_changed(row) if clinically_changed else None
            ),
        ):
            continue
        candidate_rows += 1
        slim = {field: str(row.get(field) or "") for field in _QUERY_FIELDS}
        bucket = rows_by_key.setdefault(_variant_key(row), [])
        if slim not in bucket:
            bucket.append(slim)
    groups = {
        key: litvar2_store.query_identifiers(rows)
        for key, rows in rows_by_key.items()
    }
    return groups, candidate_rows


def _payload(result: dict[str, object]) -> dict[str, str]:
    return {
        "LITVAR2_ID": str(result.get("litvar_id") or ""),
        "LITVAR2_RSID": str(result.get("rsid") or ""),
        "LITVAR2_PMID_COUNT": str(result.get("pmids_count") or 0),
        "LITVAR2_PMIDS_TOP5": ",".join(
            str(value) for value in (result.get("pmids") or [])
            if str(value).isdigit()
        ),
        "LITVAR2_DATASET_DATE": str(result.get("dataset_date") or ""),
        "LITVAR2_MATCH_METHOD": str(result.get("match_method") or ""),
        "LITVAR2_STATUS": str(result.get("status") or ""),
        "LITVAR2_URL": str(result.get("url") or ""),
        "LITVAR2_SOURCES_JSON": json.dumps(
            result.get("source_records") or [],
            ensure_ascii=False,
            separators=(",", ":"),
        ),
        "LITVAR2_CANDIDATES_JSON": json.dumps(
            result.get("candidates") or [],
            ensure_ascii=False,
            separators=(",", ":"),
        ),
        "LITVAR2_GENE": str(result.get("gene") or "") if result.get("status") == "hit" else "",
        "LITVAR2_NAME": str(result.get("name") or "") if result.get("status") == "hit" else "",
        "LITVAR2_MATCH_NOTE": str(result.get("match_note") or ""),
    }


class SharedLookup:
    """One read-only connection + memo shared by every TSV of a batch.

    A result depends only on the identifiers of the variant group, so the
    memo key includes them; identical groups across samples hit the DB once.
    """

    def __init__(self, db_path: Path):
        self.db_path = Path(db_path)
        self.conn = litvar2_store.open_readonly(db_path)
        self.memo: dict[tuple, dict[str, object]] = {}

    def lookup(self, identifiers: dict[str, list]) -> dict[str, object]:
        memo_key = (
            tuple(identifiers["rsids"]),
            tuple(tuple(pair) for pair in identifiers["pairs"]),
        )
        if memo_key not in self.memo:
            if self.conn is None:  # closed before forking workers; reopen on a miss
                self.conn = litvar2_store.open_readonly(self.db_path)
            self.memo[memo_key] = litvar2_store.lookup_variant(
                self.conn,
                rsids=identifiers["rsids"],
                pairs=identifiers["pairs"],
            )
        return self.memo[memo_key]

    def close(self) -> None:
        if self.conn is not None:
            self.conn.close()
            self.conn = None


def annotate_tsv(
    tsv: Path,
    db_path: Path,
    *,
    test_type: str,
    marker_path: Path | None = None,
    shared: SharedLookup | None = None,
) -> dict[str, int]:
    tsv = Path(tsv)
    groups, candidate_rows = _candidate_groups(tsv, test_type=test_type)
    results: dict[tuple[str, str, str, str], dict[str, str]] = {}
    counts = {"hit": 0, "no_match": 0, "ambiguous": 0}
    own = shared is None
    shared = shared or SharedLookup(db_path)
    try:
        for key, identifiers in groups.items():
            result = shared.lookup(identifiers)
            status = str(result.get("status") or "no_match")
            if status in counts:
                counts[status] += 1
            results[key] = _payload(result)
    finally:
        if own:
            shared.close()

    with tsv.open("r", encoding="utf-8", newline="") as src:
        reader = csv.DictReader(src, delimiter="\t")
        if not reader.fieldnames:
            raise RuntimeError(f"empty TSV: {tsv}")
        fieldnames = list(reader.fieldnames)
        for field in OUT_FIELDS:
            if field not in fieldnames:
                fieldnames.append(field)
        fd, tmp_name = tempfile.mkstemp(
            prefix=f".{tsv.name}.",
            suffix=".tmp",
            dir=str(tsv.parent),
            text=True,
        )
        try:
            with os.fdopen(fd, "w", encoding="utf-8", newline="") as dst:
                writer = csv.DictWriter(
                    dst,
                    fieldnames=fieldnames,
                    delimiter="\t",
                    extrasaction="ignore",
                    lineterminator="\n",
                )
                writer.writeheader()
                for row in reader:
                    payload = results.get(_variant_key(row))
                    for field in OUT_FIELDS:
                        row[field] = payload.get(field, "") if payload else ""
                    writer.writerow(row)
            os.replace(tmp_name, tsv)
        except Exception:
            try:
                os.unlink(tmp_name)
            except OSError:
                pass
            raise
    stats = {
        "candidate_rows": candidate_rows,
        "candidate_variants": len(groups),
        **counts,
    }
    if marker_path is not None:
        metadata = litvar2_store.database_metadata(db_path)
        marker = {
            "schema_version": 1,
            "status": "complete",
            # Keep the established marker value for on-demand cache
            # compatibility; the underlying predicate is now the shared
            # authoritative final-review retention rule.
            "scope": "review_candidates",
            "dataset_date": str(metadata.get("dataset_date") or ""),
            "source_sha256": str(metadata.get("source_sha256") or ""),
            "record_count": int(metadata.get("record_count") or 0),
            "annotated_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            **stats,
        }
        marker_path = Path(marker_path)
        marker_path.parent.mkdir(parents=True, exist_ok=True)
        tmp = marker_path.with_suffix(marker_path.suffix + ".tmp")
        tmp.write_text(
            json.dumps(marker, ensure_ascii=False, indent=2),
            encoding="utf-8",
        )
        os.replace(tmp, marker_path)
    return stats


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tsv", required=True, type=Path)
    parser.add_argument("--db", type=Path, default=LITVAR2_DB)
    parser.add_argument("--test-type", choices=["WES", "WGS"], default="WES")
    parser.add_argument("--marker", type=Path)
    args = parser.parse_args()
    if not args.db.is_file():
        print(f"[litvar2] local database not found, skipped: {args.db}")
        return 0
    try:
        stats = annotate_tsv(
            args.tsv,
            args.db,
            test_type=args.test_type,
            marker_path=args.marker,
        )
    except Exception as exc:
        # Literature lookup is reviewer context, never a release gate.
        print(
            f"[litvar2] WARNING: local annotation failed, skipped: {exc}",
            file=sys.stderr,
        )
        return 0
    print(
        "[litvar2] "
        + " ".join(f"{key}={value}" for key, value in stats.items())
        + f" db={args.db}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
