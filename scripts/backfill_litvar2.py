#!/usr/bin/env python3
"""Re-run the LitVar2 lookup for samples whose tertiary analysis is finished.

Use after the LitVar2 matching rules or the local LitVar2 database change
(v10.154 changed both: rebuild the database first, then run this).  New
analyses don't need it; the post-processing step does the same lookup.

What it reads and writes, per sample (only samples with a finished tertiary
layout and a current sparse overlay):

    03_acmg/<source>.snv_indel.acmg.tsv   read only, never written
    08_postprocessing/<sid>.snv_annotations.sqlite
        LITVAR2_* fields replaced in place (other annotations untouched);
        updated on a local copy and swapped in atomically
    08_postprocessing/<sid>.flank_rescue.annotated.tsv  (if present)
        LITVAR2_* columns re-annotated
    08_postprocessing/<sid>.snv_indel.review.tsv
        LITVAR2_* columns patched when the review TSV was current; otherwise
        left alone and rebuilt by the platform the next time the case opens
    08_postprocessing/<sid>.litvar2_annotation.json   marker rewritten

The variants looked up are the same as in post-processing: every variant that
the review TSV keeps (snv_review.is_review_retained), all transcript rows of
such a variant get the result.

Default is a dry run: lookups are done and the number of variants whose
LitVar2 record changes is printed, nothing is written.  Add --apply to write.

Usage:
    "$NGS_UI_VENV_PYTHON" scripts/backfill_litvar2.py --all            # dry run
    "$NGS_UI_VENV_PYTHON" scripts/backfill_litvar2.py --all --apply
    "$NGS_UI_VENV_PYTHON" scripts/backfill_litvar2.py SID1 SID2 --apply
"""
from __future__ import annotations

import argparse
import csv
import fcntl
import json
import os
import shutil
import signal
import sqlite3
import sys
import tempfile
import time
from datetime import datetime, timezone
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "backend"))
sys.path.insert(0, str(REPO / "scripts"))

from app import config  # noqa: E402
from app.services import litvar2_store  # noqa: E402
from app.services import sample_layout as layout  # noqa: E402
from app.services import flank_rescue, snv_overlay, snv_review  # noqa: E402
from app.services.snv_overlay import KEY_FIELDS  # noqa: E402

import annotate_litvar2 as al  # noqa: E402
import backfill_inhouse_af as bia  # noqa: E402

csv.field_size_limit(16 * 1024 * 1024)
OUT_FIELDS = tuple(al.OUT_FIELDS)
_T0 = time.monotonic()


def log(msg: str) -> None:
    print(f"      [{time.monotonic() - _T0:7.1f}s] {msg}", flush=True)


# ---------------------------------------------------------------------------
# Locks


def acquire_sample_lock(sample_id: str):
    """The non-blocking per-sample lock the tertiary worker holds."""
    lock_dir = config.TERTIARY_JOBS_DIR / ".sample_locks"
    lock_dir.mkdir(parents=True, exist_ok=True)
    handle = (lock_dir / f"{sample_id}.lock").open("a+", encoding="utf-8")
    try:
        fcntl.flock(handle.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError as exc:
        handle.close()
        raise RuntimeError(f"三級分析正在處理 {sample_id}，略過") from exc
    handle.seek(0)
    handle.truncate()
    handle.write(f"pid={os.getpid()} litvar2_backfill\n")
    handle.flush()
    return handle


def release(handle) -> None:
    if handle is None:
        return
    try:
        fcntl.flock(handle.fileno(), fcntl.LOCK_UN)
    finally:
        handle.close()


def acquire_review_lock(review: Path):
    """Same lock snv_review takes while it builds the review TSV."""
    lock = review.with_name("." + review.name + ".lock")
    handle = lock.open("a")
    fcntl.flock(handle, fcntl.LOCK_EX)
    return handle


# ---------------------------------------------------------------------------
# Lookup


def _raw_groups(raw: Path, overlay: Path, test_type: str):
    """Query identifiers for every review-retained variant of the raw TSV."""
    with snv_overlay.OverlayReader(raw, overlay) as reader:
        changed = reader.keys_with_field_values(
            "CLINVAR_CHANGE", set(snv_review._CLINVAR_CHANGE_RESCUES),
        )
    bed = snv_review.load_candidate_bed()
    with raw.open("r", encoding="utf-8", newline="") as handle:
        return al.groups_from_rows(
            csv.DictReader(handle, delimiter="\t"),
            test_type=test_type,
            bed=bed,
            clinically_changed=lambda row: snv_overlay.row_key(row) in changed,
        )


def _clean(payload: dict) -> dict[str, str]:
    return {field: str(value) for field, value in payload.items() if str(value or "")}


def lookup_all(groups, shared: al.SharedLookup) -> tuple[dict, dict]:
    results: dict[tuple, dict[str, str]] = {}
    counts = {"hit": 0, "no_match": 0, "ambiguous": 0}
    for key, identifiers in groups.items():
        result = shared.lookup(identifiers)
        status = str(result.get("status") or "no_match")
        if status in counts:
            counts[status] += 1
        results[key] = al._payload(result)
    return results, counts


def _variant_key_from_row_key(row_key: str) -> tuple | None:
    try:
        values = json.loads(row_key)
    except (TypeError, json.JSONDecodeError):
        return None
    if not isinstance(values, list) or len(values) < 4:
        return None
    return al._variant_key(dict(zip(("CHROM", "POS", "REF", "ALT"), values[:4])))


def old_litvar2_by_variant(overlay: Path) -> dict[tuple, dict[str, str]]:
    old: dict[tuple, dict[str, str]] = {}
    with sqlite3.connect(f"file:{overlay}?mode=ro", uri=True) as conn:
        for row_key, raw_payload in conn.execute(
            "SELECT row_key, payload_json FROM annotations "
            "WHERE payload_json LIKE '%\"LITVAR2_%'"
        ):
            key = _variant_key_from_row_key(row_key)
            try:
                payload = json.loads(raw_payload)
            except (TypeError, json.JSONDecodeError):
                continue
            if key is None or not isinstance(payload, dict):
                continue
            fields = {k: str(v) for k, v in payload.items() if k.startswith("LITVAR2_")}
            if fields and key not in old:
                old[key] = fields
    return old


def summarize_changes(old: dict, results: dict) -> tuple[int, list[str]]:
    changed = 0
    examples: list[str] = []
    for key in sorted(set(old) | set(results)):
        before = old.get(key, {})
        after = _clean(results.get(key, {}))
        b = (before.get("LITVAR2_STATUS", ""), before.get("LITVAR2_ID", ""))
        a = (after.get("LITVAR2_STATUS", ""), after.get("LITVAR2_ID", ""))
        if b == a:
            continue
        changed += 1
        if len(examples) < 5:
            examples.append(
                f"chr{key[0]}:{key[1]} {key[2]}>{key[3]}  "
                f"{b[0] or '-'} {b[1] or ''} -> {a[0] or '-'} {a[1] or ''}"
                + (f" ({after.get('LITVAR2_NAME')})" if after.get("LITVAR2_NAME") else "")
            )
    return changed, examples


# ---------------------------------------------------------------------------
# Writes


def update_overlay(raw: Path, overlay: Path, results: dict) -> int:
    """Replace LITVAR2_* in the overlay; returns rows that now carry LitVar2."""
    with raw.open("r", encoding="utf-8", newline="") as handle:
        header = next(csv.reader(handle, delimiter="\t"), None) or []
    if any(field in header for field in OUT_FIELDS):
        raise RuntimeError(f"raw TSV already has LITVAR2 columns: {raw}")
    cols = {name: i for i, name in enumerate(header)}
    key_idx = [cols.get(field) for field in KEY_FIELDS]
    var_idx = [cols.get(field) for field in ("CHROM", "POS", "REF", "ALT")]
    if any(i is None for i in var_idx):
        raise RuntimeError(f"{raw} has no CHROM/POS/REF/ALT columns")

    new: dict[str, dict[str, str]] = {}
    with raw.open("r", encoding="utf-8", newline="") as handle:
        rdr = csv.reader(handle, delimiter="\t")
        next(rdr, None)
        for row in rdr:
            cell = lambda i: row[i] if i is not None and i < len(row) else ""  # noqa: E731
            vkey = al._variant_key(dict(zip(("CHROM", "POS", "REF", "ALT"),
                                            (cell(i) for i in var_idx))))
            payload = results.get(vkey)
            if not payload:
                continue
            fields = _clean(payload)
            if fields:
                new[json.dumps([cell(i) for i in key_idx], ensure_ascii=False,
                               separators=(",", ":"))] = fields

    before = overlay.stat()
    wdir = bia._work_dir(overlay, before.st_size)
    fd, tmp_name = tempfile.mkstemp(dir=str(wdir), prefix=overlay.name + ".", suffix=".work")
    os.close(fd)
    work = Path(tmp_name)
    try:
        shutil.copyfile(overlay, work)
        conn = sqlite3.connect(work, isolation_level=None)
        try:
            conn.execute("PRAGMA journal_mode=OFF")
            conn.execute("PRAGMA synchronous=OFF")
            conn.execute("BEGIN IMMEDIATE")
            payloads: dict[str, dict] = {}
            for row_key, raw_payload in conn.execute(
                "SELECT row_key, payload_json FROM annotations "
                "WHERE payload_json LIKE '%\"LITVAR2_%'"
            ):
                try:
                    payloads[row_key] = json.loads(raw_payload)
                except (TypeError, json.JSONDecodeError):
                    payloads[row_key] = {}
            missing = [key for key in new if key not in payloads]
            for start in range(0, len(missing), 800):
                part = missing[start:start + 800]
                marks = ",".join("?" for _ in part)
                for row_key, raw_payload in conn.execute(
                    f"SELECT row_key, payload_json FROM annotations WHERE row_key IN ({marks})",
                    part,
                ):
                    try:
                        payloads[row_key] = json.loads(raw_payload)
                    except (TypeError, json.JSONDecodeError):
                        payloads[row_key] = {}
            upserts, deletes = [], []
            for row_key in set(payloads) | set(new):
                payload = payloads.get(row_key) or {}
                merged = {k: v for k, v in payload.items() if not str(k).startswith("LITVAR2_")}
                merged.update(new.get(row_key, {}))
                if merged:
                    upserts.append((row_key, json.dumps(merged, ensure_ascii=False)))
                else:
                    deletes.append((row_key,))
            conn.executemany(
                "INSERT INTO annotations(row_key, payload_json) VALUES (?, ?) "
                "ON CONFLICT(row_key) DO UPDATE SET payload_json = excluded.payload_json",
                upserts,
            )
            conn.executemany("DELETE FROM annotations WHERE row_key = ?", deletes)
            meta = dict(conn.execute("SELECT key, value FROM meta").fetchall())
            raw_fields = json.loads(meta.get("raw_fields_json") or "null") or header
            fields = json.loads(meta.get("annotated_fields_json") or "null") or list(header)
            fields += [field for field in OUT_FIELDS if field not in fields]
            meta.update({
                "annotated_fields_json": json.dumps(fields, ensure_ascii=False),
                "overlay_fields_json": json.dumps(
                    sorted(set(fields) - set(raw_fields)), ensure_ascii=False),
                "overlay_rows": str(conn.execute(
                    "SELECT count(*) FROM annotations").fetchone()[0]),
            })
            conn.executemany("INSERT OR REPLACE INTO meta(key, value) VALUES (?, ?)",
                             sorted(meta.items()))
            conn.execute("COMMIT")
        finally:
            conn.close()
        bia._install(work, overlay, before)
    finally:
        work.unlink(missing_ok=True)
    return len(new)


def patch_tsv_columns(path: Path, values_for) -> int:
    """Rewrite only the LITVAR2_* columns of a TSV; returns rows written."""
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fieldnames = list(reader.fieldnames or [])
        if not fieldnames:
            return 0
        fieldnames += [field for field in OUT_FIELDS if field not in fieldnames]
        fd, tmp_name = tempfile.mkstemp(prefix=f".{path.name}.", suffix=".tmp",
                                        dir=str(path.parent), text=True)
        count = 0
        try:
            with os.fdopen(fd, "w", encoding="utf-8", newline="") as out:
                writer = csv.DictWriter(out, fieldnames=fieldnames, delimiter="\t",
                                        extrasaction="ignore", lineterminator="\n")
                writer.writeheader()
                for row in reader:
                    payload = values_for(al._variant_key(row)) or {}
                    for field in OUT_FIELDS:
                        row[field] = payload.get(field, "")
                    writer.writerow(row)
                    count += 1
            try:
                st = path.stat()
                os.chmod(tmp_name, st.st_mode & 0o7777)
            except OSError:
                pass
            os.replace(tmp_name, path)
        except BaseException:
            Path(tmp_name).unlink(missing_ok=True)
            raise
    return count


def write_marker(marker: Path, db: Path, stats: dict) -> None:
    metadata = litvar2_store.database_metadata(db)
    payload = {
        "schema_version": 1,
        "status": "complete",
        "scope": "review_candidates",
        "dataset_date": str(metadata.get("dataset_date") or ""),
        "source_sha256": str(metadata.get("source_sha256") or ""),
        "record_count": int(metadata.get("record_count") or 0),
        "annotated_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "backfill": True,
        **stats,
    }
    marker.parent.mkdir(parents=True, exist_ok=True)
    tmp = marker.with_suffix(marker.suffix + ".tmp")
    tmp.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
    os.replace(tmp, marker)


# ---------------------------------------------------------------------------


def process(sid: str, db: Path, shared: al.SharedLookup, *, apply: bool) -> str:
    if not layout.uses_unified_layout(sid):
        return "skip: 不是新版三級資料夾"
    raw = layout.snv_raw_tsv(sid)
    if not raw.is_file() or bia.is_ui_copy(raw):
        return f"skip: 找不到 03_acmg SNV TSV（{raw}）"
    p = bia.derived_paths(sid)
    overlay = p["overlay"]
    if not overlay.is_file():
        return "skip: 沒有註解 overlay"
    if not snv_overlay.is_current(raw, overlay):
        return "skip: overlay 已過期（03 TSV 在後處理後被改過），請重跑三級"

    old_manifest = bia._read_json(p["manifest"])
    test_type = bia.sample_test_type(sid, old_manifest)
    review = p["review"]
    rescue = flank_rescue.review_rescue_path(review)
    rescue = rescue if rescue is not None and rescue.is_file() else None

    groups, candidate_rows = _raw_groups(raw, overlay, test_type)
    results, counts = lookup_all(groups, shared)
    changed, examples = summarize_changes(old_litvar2_by_variant(overlay), results)
    log(f"{len(groups):,} 個變異（hit {counts['hit']:,}、ambiguous {counts['ambiguous']:,}、"
        f"no_match {counts['no_match']:,}），LitVar2 紀錄改變 {changed:,} 個")
    for line in examples:
        log(f"  {line}")
    if not apply:
        return "dry-run"

    lock = acquire_sample_lock(sid)
    review_lock = None
    try:
        review_lock = acquire_review_lock(review)
        # Was the review TSV current before this update?
        review_current = False
        if review.is_file() and old_manifest:
            source = snv_review._base_review_source(raw, test_type.upper(), overlay, rescue)
            review_current = not snv_review._base_changes(old_manifest, source)

        rows = update_overlay(raw, overlay, results)
        log(f"overlay 更新（{rows:,} 列有 LitVar2）")

        rescue_values: dict[tuple, dict[str, str]] = {}
        if rescue is not None:
            al.annotate_tsv(rescue, db, test_type=test_type, shared=shared)
            with rescue.open("r", encoding="utf-8", newline="") as handle:
                for row in csv.DictReader(handle, delimiter="\t"):
                    rescue_values.setdefault(
                        al._variant_key(row), {f: row.get(f, "") for f in OUT_FIELDS})
            log("flank rescue 檔已重新查詢")

        if review_current:
            patch_tsv_columns(
                review,
                lambda key: results.get(key) or rescue_values.get(key),
            )
            manifest = dict(old_manifest)
            manifest["overlay"] = snv_overlay.overlay_signature(raw, overlay)
            if rescue is not None:
                st = rescue.stat()
                manifest[snv_review.RESCUE_KEY] = {"size": st.st_size, "mtime_ns": st.st_mtime_ns}
            snv_review._write_manifest(p["manifest"], manifest)
            log("review TSV 已更新 LitVar2 欄位")
        else:
            log("review TSV 不是最新，下次開啟個案時由平台重建")

        write_marker(
            layout.litvar2_marker_path(sid, for_write=True),
            db,
            {"candidate_rows": candidate_rows, "candidate_variants": len(groups), **counts},
        )
    finally:
        release(review_lock)
        release(lock)
    return "done"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("samples", nargs="*", help="sample IDs")
    ap.add_argument("--all", action="store_true", help="every finished tertiary sample")
    ap.add_argument("--apply", action="store_true", help="write (default: dry run)")
    ap.add_argument("--db", default=None, help="LitVar2 SQLite (default: platform DB)")
    ap.add_argument("--tmp-dir", default="", help="local scratch for the overlay copy")
    ap.add_argument("--continue-on-error", action="store_true")
    args = ap.parse_args()
    if not args.samples and not args.all:
        ap.error("give sample IDs or --all")
    bia.WORK_TMP = args.tmp_dir
    signal.signal(signal.SIGTERM, lambda *_: sys.exit(143))

    db = Path(args.db) if args.db else litvar2_store._live("LITVAR2_DB")
    if not db.is_file():
        print(f"ERROR: LitVar2 資料庫不存在：{db}", file=sys.stderr)
        return 1
    schema = litvar2_store.database_metadata(db).get("schema_version")
    if schema != litvar2_store.SCHEMA_VERSION:
        print(f"ERROR: LitVar2 資料庫是 schema {schema}，需要 {litvar2_store.SCHEMA_VERSION}。\n"
              f"       請先在首頁按「更新 LitVar2」或執行 scripts/update_litvar2_db.py 重建。",
              file=sys.stderr)
        return 1

    sids = args.samples or sorted(layout.iter_sample_ids())
    print(f"LitVar2 backfill：{len(sids)} 個個案（{'寫入' if args.apply else 'dry run，不寫入'}）")
    print(f"  DB  : {db}（{litvar2_store.database_metadata(db).get('dataset_date')}）")
    totals = {"done": 0, "dry-run": 0, "skip": 0, "fail": 0}
    shared = al.SharedLookup(db)
    try:
        for sid in sids:
            print(f"  • {sid}", flush=True)
            try:
                outcome = process(sid, db, shared, apply=args.apply)
            except Exception as exc:  # noqa: BLE001
                totals["fail"] += 1
                print(f"  ! {sid}: {exc}", file=sys.stderr, flush=True)
                if not args.continue_on_error and "三級分析正在處理" not in str(exc):
                    print("停止（加 --continue-on-error 可繼續）", file=sys.stderr)
                    break
                continue
            if outcome.startswith("skip"):
                totals["skip"] += 1
                log(outcome)
            else:
                totals[outcome] += 1
    finally:
        shared.close()
    print(f"完成：寫入 {totals['done']}、dry run {totals['dry-run']}、"
          f"略過 {totals['skip']}、失敗 {totals['fail']}")
    return 1 if totals["fail"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
