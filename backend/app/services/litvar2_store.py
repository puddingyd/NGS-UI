"""Local LitVar2 bulk-data index and variant lookup helpers.

The official LitVar2 dataset is a large gzip-compressed JSON export.  This
module streams either a JSON array or newline-delimited JSON without loading
the file into memory, and builds a compact SQLite index containing only the
fields needed by the reviewer card:

* exact LitVar2 variant ID / rsID
* gene + HGVS aliases for rsID-less fallback
* PMID count and the first five PMIDs in source order
* the bulk file's HTTP Last-Modified date

The live database is replaced atomically only after the new index passes
``PRAGMA quick_check``.  Existing tertiary readers therefore keep using a
complete old inode while an update is being downloaded or built.
"""
from __future__ import annotations

import email.utils
import gzip
import hashlib
import json
import os
import re
import shutil
import sqlite3
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from typing import Callable, Iterable, Iterator, TextIO

from .. import config
from ..config import LITVAR2_BULK_URL

_LIVE = ("LITVAR2_BULK_PATH", "LITVAR2_DB", "LITVAR2_DIR", "LITVAR2_MANIFEST_PATH")


def __getattr__(name):
    # Host-specific locations, resolved on each access (settings page).
    if name in _LIVE:
        return getattr(config, name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def _live(name: str) -> Path:
    value = globals().get(name)
    return Path(value if value is not None else getattr(config, name))


# Schema 3 (2026-12-29): aliases are stored in identity form with a source
# rank (1 = LitVar2 main name, 2 = text-mined synonym) so lookups can tell a
# curated name from a noisy literature mention.
SCHEMA_VERSION = "3"
SUPPORTED_SCHEMA_VERSIONS = {"1", "2", SCHEMA_VERSION}
ALIAS_PRIMARY = 1
ALIAS_SYNONYM = 2
# Match notes (LITVAR2_MATCH_NOTE): empty = names agree.
NOTE_NAME_DIFFERS = "name_differs"
NOTE_SYNONYM = "synonym"
_PRIMARY_FIELDS = ("hgvs", "hgvs_prot", "name")
_SECONDARY_FIELDS = ("all_hgvs", "synonyms")
_COUNTED_ALIAS_RE = re.compile(r"^\s*\d+\s*\|\s*(.+)$")
_RS_LEVEL_ID_RE = re.compile(r"(?i)^litvar@rs\d+##$")
CHUNK_SIZE = 1024 * 1024
DOWNLOAD_RETRIES = 4
DOWNLOAD_TIMEOUT_SECONDS = 120
_RSID_RE = re.compile(r"(?i)\brs(\d+)\b")
_CLINGEN_CA_RE = re.compile(r"(?i)\bCA\d+\b")
_HGVS_RE = re.compile(
    r"(?i)(?:^|:)(?:c|g|m|n|p|r)\.[A-Za-z0-9_*?+>\-=()\[\];:.]+$"
)
_AA_THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "SEC": "U", "PYL": "O", "TER": "*",
}
Progress = Callable[[str, dict[str, object]], None]


class LitVar2Error(RuntimeError):
    """Raised when a bulk download or index build is not publishable."""


def _notify(progress: Progress | None, step: str, **fields: object) -> None:
    if progress:
        progress(step, fields)


def _atomic_json(path: Path, payload: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(
        json.dumps(payload, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    os.replace(tmp, path)


def _read_json(path: Path) -> dict:
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return {}
    return value if isinstance(value, dict) else {}


def _flatten_strings(value) -> Iterator[str]:
    if value is None:
        return
    if isinstance(value, str):
        text = value.strip()
        if text:
            yield text
        return
    if isinstance(value, dict):
        for nested in value.values():
            yield from _flatten_strings(nested)
        return
    if isinstance(value, (list, tuple, set)):
        for nested in value:
            yield from _flatten_strings(nested)
        return
    text = str(value).strip()
    if text:
        yield text


def _read_more(handle: TextIO, buffer: str, cursor: int) -> tuple[str, int, bool]:
    if cursor:
        buffer = buffer[cursor:]
        cursor = 0
    chunk = handle.read(CHUNK_SIZE)
    return buffer + chunk, cursor, not bool(chunk)


def iter_json_values(handle: TextIO) -> Iterator[dict]:
    """Yield records from a JSON array or sequential/JSONL objects.

    ``json.JSONDecoder.raw_decode`` is retried as chunks arrive.  Memory use is
    bounded by the largest individual LitVar2 record rather than the complete
    decompressed dataset.
    """
    decoder = json.JSONDecoder()
    buffer = ""
    cursor = 0
    eof = False
    mode: str | None = None

    while True:
        while True:
            while cursor < len(buffer) and buffer[cursor].isspace():
                cursor += 1
            if cursor < len(buffer) or eof:
                break
            buffer, cursor, eof = _read_more(handle, buffer, cursor)

        if mode is None:
            if cursor >= len(buffer):
                return
            if buffer[cursor] == "[":
                mode = "array"
                cursor += 1
            else:
                mode = "values"

        while True:
            while cursor < len(buffer) and (
                buffer[cursor].isspace()
                or (mode == "array" and buffer[cursor] == ",")
            ):
                cursor += 1
            if cursor < len(buffer) or eof:
                break
            buffer, cursor, eof = _read_more(handle, buffer, cursor)

        if mode == "array" and cursor < len(buffer) and buffer[cursor] == "]":
            return
        if cursor >= len(buffer) and eof:
            return

        try:
            value, end = decoder.raw_decode(buffer, cursor)
        except json.JSONDecodeError as exc:
            if eof:
                raise LitVar2Error(
                    f"invalid/truncated LitVar2 JSON near character {exc.pos}: {exc.msg}"
                ) from exc
            buffer, cursor, eof = _read_more(handle, buffer, cursor)
            continue

        cursor = end
        if isinstance(value, dict):
            yield value

        if cursor > CHUNK_SIZE * 2:
            buffer = buffer[cursor:]
            cursor = 0


def iter_bulk_records(path: Path) -> Iterator[dict]:
    with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
        yield from iter_json_values(handle)


def normalize_rsid(value: str) -> str:
    match = _RSID_RE.search(str(value or ""))
    return f"rs{match.group(1)}" if match else ""


def normalize_gene(value: str) -> str:
    return str(value or "").strip().upper()


def normalize_hgvs(value: str) -> str:
    text = urllib.parse.unquote(str(value or "")).strip()
    if ":" in text:
        prefix, suffix = text.rsplit(":", 1)
        if re.search(r"(?i)(?:^|\.)(?:c|g|m|n|p|r)$", suffix.split(".", 1)[0]):
            text = suffix
        elif re.match(r"(?i)^(?:c|g|m|n|p|r)\.", suffix):
            text = suffix
    text = re.sub(r"\s+", "", text)
    return text.upper()


def normalize_hgvs_identity(value: str) -> str:
    """Normalize equivalent compact/three-letter protein HGVS for grouping."""
    text = normalize_hgvs(value)
    if not text.startswith("P."):
        return text
    body = text[2:].replace("(", "").replace(")", "")
    for three, one in _AA_THREE_TO_ONE.items():
        body = re.sub(three, one, body, flags=re.IGNORECASE)
    body = body.upper()
    # One-letter stop written as X (p.R306X, p.Q12Rfsx5) equals p.R306*.
    body = re.sub(r"(?<=\d)X$", "*", body)
    body = body.replace("FSX", "FS*")
    return "P." + body


def hgvs_query_forms(value: str) -> list[str]:
    """Alias strings to try for one HGVS value, across index schemas.

    Schema 3 stores identity forms; schemas 1-2 stored ``normalize_hgvs``
    (three-letter or one-letter protein as written, stop as X)."""
    forms: list[str] = []
    for form in (normalize_hgvs_identity(value), normalize_hgvs(value)):
        if form and form not in forms:
            forms.append(form)
    identity = normalize_hgvs_identity(value)
    if identity.startswith("P.") and "*" in identity:
        legacy = identity.replace("FS*", "FSX")
        legacy = re.sub(r"\*$", "X", legacy)
        if legacy not in forms:
            forms.append(legacy)
    return forms


_SUBSTITUTION_SITE_RE = re.compile(r"^([CGMNR]\.[0-9_+\-*]+[ACGTU]+)>([ACGTU]+)$")
_PROTEIN_SITE_RE = re.compile(r"^(P\.[A-Z*]\d+)([A-Z*]+)$")


def _allele_site(identity: str) -> tuple[str, str] | None:
    """(site, change) for a simple substitution, e.g. C.799C>T -> (C.799C, T)."""
    for pattern in (_SUBSTITUTION_SITE_RE, _PROTEIN_SITE_RE):
        match = pattern.match(identity)
        if match:
            return match.group(1), match.group(2)
    return None


def _looks_hgvs(value: str) -> bool:
    text = urllib.parse.unquote(str(value or "")).strip()
    return bool(_HGVS_RE.search(text.replace(" ", "")))


def _human_record(record: dict) -> bool:
    tax_ids = set(
        _flatten_strings(record.get("data_tax_id"))
    ) | set(_flatten_strings(record.get("data_species_id")))
    return not tax_ids or "9606" in tax_ids


def _record_rsids(record: dict) -> list[str]:
    values: list[str] = []
    for raw in (
        record.get("rsid"),
        record.get("data_snp_id"),
        record.get("_id"),
    ):
        for text in _flatten_strings(raw):
            rsid = normalize_rsid(text)
            if not rsid and text.isdigit():
                rsid = f"rs{text}"
            if rsid and rsid not in values:
                values.append(rsid)
    return values


def _record_genes(record: dict) -> list[str]:
    values: list[str] = []
    for text in _flatten_strings(record.get("gene")):
        gene = normalize_gene(text)
        if gene and gene not in values:
            values.append(gene)
    return values


def _field_hgvs(record: dict, field: str) -> list[str]:
    values: list[str] = []
    for text in _flatten_strings(record.get(field)):
        counted = _COUNTED_ALIAS_RE.match(text)
        if counted:  # all_hgvs entries are "<mentions>|<hgvs>"
            text = counted.group(1)
        if not _looks_hgvs(text):
            continue
        hgvs = normalize_hgvs(text)
        if hgvs and hgvs not in values:
            values.append(hgvs)
    return values


def _record_hgvs(record: dict) -> list[str]:
    values: list[str] = []
    for field in _PRIMARY_FIELDS + _SECONDARY_FIELDS:
        for hgvs in _field_hgvs(record, field):
            if hgvs not in values:
                values.append(hgvs)
    return values


def _record_primary_hgvs(record: dict) -> list[str]:
    """Identity forms of LitVar2's own names for the record.

    ``hgvs``/``hgvs_prot``/``name`` are LitVar2's normalized names; when a
    record has none of them, its ``all_hgvs`` list is the best available."""
    fields = _PRIMARY_FIELDS
    if not any(_field_hgvs(record, field) for field in fields):
        fields = ("all_hgvs",)
    values: list[str] = []
    for field in fields:
        for hgvs in _field_hgvs(record, field):
            identity = normalize_hgvs_identity(hgvs)
            if identity and identity not in values:
                values.append(identity)
    return values


def _record_display_name(record: dict) -> str:
    names: list[str] = []
    seen: set[str] = set()
    for field in _PRIMARY_FIELDS:
        for text in _flatten_strings(record.get(field)):
            text = text.strip()
            if not _looks_hgvs(text):
                continue
            key = normalize_hgvs_identity(text)
            if key and key not in seen:
                seen.add(key)
                names.append(text.rsplit(":", 1)[-1] if ":" in text else text)
    return "; ".join(names[:3])


def _record_clingen_ids(record: dict) -> list[str]:
    values: list[str] = []
    for field in ("clingen_id", "clingen_ids", "_id"):
        for text in _flatten_strings(record.get(field)):
            for ca in _CLINGEN_CA_RE.findall(text):
                ca = ca.upper()
                if ca not in values:
                    values.append(ca)
    return values


def _record_pmids(record: dict) -> list[str]:
    values: list[str] = []
    for raw in _flatten_strings(record.get("pmids")):
        for token in re.findall(r"\d+", raw):
            if token and token not in values:
                values.append(token)
    return values


def _to_int(value, default: int = 0) -> int:
    try:
        return int(value)
    except (TypeError, ValueError):
        return default


def _database_meta(conn: sqlite3.Connection) -> dict[str, str]:
    try:
        rows = conn.execute("SELECT key, value FROM meta").fetchall()
    except sqlite3.Error:
        return {}
    return {str(key): str(value) for key, value in rows}


def database_metadata(
    path: Path | None = None,
    *,
    verify: bool = False,
) -> dict[str, object]:
    path = Path(path) if path is not None else _live("LITVAR2_DB")
    if not path.is_file():
        return {"available": False, "path": str(path)}
    try:
        uri = f"file:{urllib.parse.quote(str(path.resolve()))}?mode=ro"
        with sqlite3.connect(uri, uri=True) as conn:
            meta = _database_meta(conn)
            tables = {
                str(row[0]) for row in conn.execute(
                    "SELECT name FROM sqlite_master WHERE type = 'table'"
                )
            }
            quick = conn.execute("PRAGMA quick_check").fetchone() if verify else ("ok",)
    except sqlite3.Error as exc:
        return {
            "available": False,
            "path": str(path),
            "error": str(exc),
        }
    schema_version = meta.get("schema_version", "")
    valid = (
        schema_version in SUPPORTED_SCHEMA_VERSIONS
        and {"meta", "variants", "hgvs_aliases"} <= tables
        and bool(quick)
        and quick[0] == "ok"
    )
    return {
        "available": valid,
        "path": str(path),
        "schema_version": schema_version,
        "dataset_date": meta.get("dataset_date", ""),
        "record_count": _to_int(meta.get("record_count")),
        "alias_count": _to_int(meta.get("alias_count")),
        "source_last_modified": meta.get("source_last_modified", ""),
        "source_sha256": meta.get("source_sha256", ""),
        **({"error": "schema/database validation failed"} if not valid else {}),
    }


def build_database(
    bulk_path: Path,
    out_path: Path,
    *,
    dataset_date: str,
    source_url: str = "",
    source_last_modified: str = "",
    source_sha256: str = "",
    progress: Progress | None = None,
) -> dict[str, object]:
    """Stream *bulk_path* and build a new slim SQLite database at *out_path*."""
    bulk_path = Path(bulk_path)
    out_path = Path(out_path)
    if not bulk_path.is_file():
        raise FileNotFoundError(bulk_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.unlink(missing_ok=True)

    processed = indexed = alias_count = 0
    started = time.monotonic()
    _notify(progress, "building-index", processed=0, indexed=0)

    with sqlite3.connect(out_path) as conn:
        conn.execute("PRAGMA journal_mode=OFF")
        conn.execute("PRAGMA synchronous=OFF")
        conn.execute("PRAGMA temp_store=FILE")
        conn.execute("CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT NOT NULL)")
        conn.execute(
            "CREATE TABLE variants ("
            "id INTEGER PRIMARY KEY,"
            "litvar_id TEXT NOT NULL,"
            "rsid TEXT NOT NULL,"
            "primary_gene TEXT NOT NULL,"
            "preferred_hgvs TEXT NOT NULL,"
            "pmids_count INTEGER NOT NULL,"
            "top_pmids_json TEXT NOT NULL,"
            "identifiers_json TEXT NOT NULL,"
            "all_pmids_json TEXT NOT NULL)"
        )
        conn.execute(
            "CREATE TABLE hgvs_aliases ("
            "gene TEXT NOT NULL,"
            "hgvs TEXT NOT NULL,"
            "variant_id INTEGER NOT NULL,"
            "source INTEGER NOT NULL)"
        )

        variant_batch: list[tuple] = []
        alias_batch: list[tuple[str, str, int, int]] = []
        next_id = 1
        for record in iter_bulk_records(bulk_path):
            processed += 1
            if not _human_record(record):
                continue
            litvar_id = str(record.get("_id") or "").strip()
            if not litvar_id:
                continue
            rsids = _record_rsids(record)
            genes = _record_genes(record)
            hgvs_values = _record_hgvs(record)
            primary_hgvs = _record_primary_hgvs(record)
            pmids = _record_pmids(record)
            pmids_count = max(_to_int(record.get("pmids_count")), len(pmids))
            preferred_hgvs = normalize_hgvs(record.get("hgvs") or "")
            if not preferred_hgvs and hgvs_values:
                preferred_hgvs = hgvs_values[0]
            variant_id = next_id
            next_id += 1
            variant_batch.append((
                variant_id,
                litvar_id,
                rsids[0] if rsids else "",
                genes[0] if genes else "",
                preferred_hgvs,
                pmids_count,
                json.dumps(pmids[:5], separators=(",", ":")),
                json.dumps(
                    {
                        "rsids": rsids,
                        "genes": genes,
                        "hgvs": hgvs_values,
                        "primary_hgvs": primary_hgvs,
                        "clingen_ids": _record_clingen_ids(record),
                        "display": _record_display_name(record),
                    },
                    ensure_ascii=False,
                    separators=(",", ":"),
                ),
                json.dumps(pmids, separators=(",", ":")),
            ))
            indexed += 1

            primary_set = set(primary_hgvs)
            ranked_aliases: dict[str, int] = {}
            for identity in primary_hgvs:
                ranked_aliases[identity] = ALIAS_PRIMARY
            for hgvs in hgvs_values:
                identity = normalize_hgvs_identity(hgvs)
                if identity and identity not in ranked_aliases:
                    ranked_aliases[identity] = (
                        ALIAS_PRIMARY if identity in primary_set else ALIAS_SYNONYM
                    )
            for gene in genes or [""]:
                for identity, source in ranked_aliases.items():
                    alias_batch.append((gene, identity, variant_id, source))
                    alias_count += 1

            if len(variant_batch) >= 10000:
                conn.executemany(
                    "INSERT INTO variants VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)",
                    variant_batch,
                )
                variant_batch.clear()
            if len(alias_batch) >= 50000:
                conn.executemany(
                    "INSERT INTO hgvs_aliases VALUES (?, ?, ?, ?)",
                    alias_batch,
                )
                alias_batch.clear()
            if processed % 100000 == 0:
                conn.commit()
                _notify(
                    progress,
                    "building-index",
                    processed=processed,
                    indexed=indexed,
                    aliases=alias_count,
                    elapsed_seconds=round(time.monotonic() - started, 1),
                )

        if variant_batch:
            conn.executemany(
                "INSERT INTO variants VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)",
                variant_batch,
            )
        if alias_batch:
            conn.executemany(
                "INSERT INTO hgvs_aliases VALUES (?, ?, ?, ?)",
                alias_batch,
            )
        if not indexed:
            raise LitVar2Error("LitVar2 bulk file produced zero human variant records")

        _notify(
            progress,
            "building-indexes",
            processed=processed,
            indexed=indexed,
            aliases=alias_count,
        )
        conn.execute("CREATE UNIQUE INDEX variants_litvar_id_idx ON variants(litvar_id)")
        conn.execute("CREATE INDEX variants_rsid_idx ON variants(rsid)")
        conn.execute(
            "CREATE INDEX hgvs_alias_lookup_idx ON hgvs_aliases(gene, hgvs)"
        )
        conn.execute("CREATE INDEX hgvs_alias_variant_idx ON hgvs_aliases(variant_id)")
        meta = {
            "schema_version": SCHEMA_VERSION,
            "dataset_date": dataset_date,
            "source_url": source_url,
            "source_last_modified": source_last_modified,
            "source_sha256": source_sha256,
            "record_count": str(indexed),
            "source_record_count": str(processed),
            "alias_count": str(alias_count),
            "built_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        }
        conn.executemany(
            "INSERT INTO meta(key, value) VALUES (?, ?)",
            sorted(meta.items()),
        )
        conn.commit()
        conn.execute("ANALYZE")
        conn.commit()

    _notify(progress, "validating-index", indexed=indexed, aliases=alias_count)
    check = database_metadata(out_path, verify=True)
    if not check.get("available"):
        raise LitVar2Error(f"new LitVar2 SQLite failed validation: {check}")
    return check


def _remote_metadata(url: str) -> dict[str, object]:
    request = urllib.request.Request(
        url,
        method="HEAD",
        headers={"User-Agent": "NCKUH-NGS-UI-LitVar2/1.0"},
    )
    with urllib.request.urlopen(
        request,
        timeout=DOWNLOAD_TIMEOUT_SECONDS,
    ) as response:
        headers = response.headers
        return {
            "source_url": url,
            "source_last_modified": headers.get("Last-Modified", ""),
            "source_etag": headers.get("ETag", ""),
            "source_content_length": _to_int(headers.get("Content-Length")),
        }


def _dataset_date(last_modified: str) -> str:
    if last_modified:
        try:
            dt = email.utils.parsedate_to_datetime(last_modified)
            return dt.date().isoformat()
        except (TypeError, ValueError, OverflowError):
            pass
    return datetime.now(timezone.utc).date().isoformat()


def _download(
    url: str,
    destination: Path,
    *,
    expected_size: int = 0,
    progress: Progress | None = None,
) -> str:
    destination.parent.mkdir(parents=True, exist_ok=True)
    last_error: Exception | None = None
    for attempt in range(DOWNLOAD_RETRIES):
        try:
            request = urllib.request.Request(
                url,
                headers={"User-Agent": "NCKUH-NGS-UI-LitVar2/1.0"},
            )
            digest = hashlib.sha256()
            downloaded = 0
            with urllib.request.urlopen(
                request,
                timeout=DOWNLOAD_TIMEOUT_SECONDS,
            ) as response, destination.open("wb") as output:
                total = _to_int(response.headers.get("Content-Length")) or expected_size
                while True:
                    chunk = response.read(CHUNK_SIZE)
                    if not chunk:
                        break
                    output.write(chunk)
                    digest.update(chunk)
                    downloaded += len(chunk)
                    if downloaded == len(chunk) or downloaded % (64 * CHUNK_SIZE) < CHUNK_SIZE:
                        _notify(
                            progress,
                            "downloading",
                            downloaded_bytes=downloaded,
                            total_bytes=total,
                            percent=round(downloaded * 100 / total, 1) if total else None,
                        )
            if expected_size and downloaded != expected_size:
                raise LitVar2Error(
                    f"download size mismatch: expected {expected_size}, got {downloaded}"
                )
            return digest.hexdigest()
        except (OSError, urllib.error.URLError, LitVar2Error) as exc:
            last_error = exc
            destination.unlink(missing_ok=True)
            if attempt + 1 < DOWNLOAD_RETRIES:
                time.sleep(min(2 ** (attempt + 1), 16))
    raise LitVar2Error(f"LitVar2 bulk download failed: {last_error}")


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while True:
            chunk = handle.read(CHUNK_SIZE)
            if not chunk:
                break
            digest.update(chunk)
    return digest.hexdigest()


def update_database(
    *,
    directory: Path | None = None,
    bulk_path: Path | None = None,
    db_path: Path | None = None,
    manifest_path: Path | None = None,
    source_url: str = LITVAR2_BULK_URL,
    local_bulk: Path | None = None,
    dataset_date: str = "",
    force: bool = False,
    progress: Progress | None = None,
) -> dict[str, object]:
    """Download/check the official bulk export and atomically publish SQLite."""
    directory = Path(directory) if directory is not None else _live("LITVAR2_DIR")
    bulk_path = Path(bulk_path) if bulk_path is not None else _live("LITVAR2_BULK_PATH")
    db_path = Path(db_path) if db_path is not None else _live("LITVAR2_DB")
    manifest_path = Path(manifest_path) if manifest_path is not None else _live("LITVAR2_MANIFEST_PATH")
    directory.mkdir(parents=True, exist_ok=True)

    remote: dict[str, object]
    candidate_bulk = bulk_path
    candidate_is_temporary = False
    if local_bulk is not None:
        local_bulk = Path(local_bulk)
        if not local_bulk.is_file():
            raise FileNotFoundError(local_bulk)
        remote = {
            "source_url": source_url or str(local_bulk),
            "source_last_modified": "",
            "source_etag": "",
            "source_content_length": local_bulk.stat().st_size,
        }
        source_sha256 = _sha256_file(local_bulk)
        if local_bulk.resolve() != bulk_path.resolve():
            candidate_bulk = bulk_path.with_suffix(bulk_path.suffix + ".building")
            candidate_bulk.unlink(missing_ok=True)
            shutil.copyfile(local_bulk, candidate_bulk)
            candidate_is_temporary = True
        else:
            candidate_bulk = local_bulk
    else:
        _notify(progress, "checking-source", source_url=source_url)
        remote = _remote_metadata(source_url)
        current = _read_json(manifest_path)
        live_database = database_metadata(db_path)
        source_unchanged = (
            bulk_path.is_file()
            and current.get("source_last_modified")
            and current.get("source_last_modified") == remote.get("source_last_modified")
            and (
                not remote.get("source_content_length")
                or current.get("source_content_length")
                == remote.get("source_content_length")
            )
        )
        unchanged = (
            not force
            and db_path.is_file()
            and source_unchanged
            and live_database.get("available")
            and live_database.get("schema_version") == SCHEMA_VERSION
        )
        if unchanged:
            result = database_metadata(db_path)
            result.update(action="already-current")
            _notify(progress, "already-current", **result)
            return result

        if not force and source_unchanged:
            # The bulk content is current but an older supported SQLite schema
            # needs rebuilding. Reuse the existing ~GB local bulk instead of
            # downloading the identical archive again.
            source_sha256 = str(current.get("source_sha256") or "")
            if not source_sha256:
                source_sha256 = _sha256_file(bulk_path)
            candidate_bulk = bulk_path
        else:
            download_tmp = bulk_path.with_suffix(bulk_path.suffix + ".download")
            source_sha256 = _download(
                source_url,
                download_tmp,
                expected_size=_to_int(remote.get("source_content_length")),
                progress=progress,
            )
            candidate_bulk = download_tmp
            candidate_is_temporary = True

    version_date = dataset_date or _dataset_date(
        str(remote.get("source_last_modified") or "")
    )
    db_tmp = db_path.with_suffix(db_path.suffix + ".building")
    try:
        result = build_database(
            candidate_bulk,
            db_tmp,
            dataset_date=version_date,
            source_url=str(remote.get("source_url") or source_url),
            source_last_modified=str(remote.get("source_last_modified") or ""),
            source_sha256=source_sha256,
            progress=progress,
        )
        _notify(progress, "promoting", dataset_date=version_date)
        if candidate_bulk.resolve() != bulk_path.resolve():
            os.replace(candidate_bulk, bulk_path)
            candidate_is_temporary = False
        os.replace(db_tmp, db_path)
    finally:
        db_tmp.unlink(missing_ok=True)
        if candidate_is_temporary:
            candidate_bulk.unlink(missing_ok=True)

    manifest = {
        **remote,
        "dataset_date": version_date,
        "source_sha256": source_sha256,
        "bulk_path": str(bulk_path),
        "database_path": str(db_path),
        "record_count": result.get("record_count", 0),
        "alias_count": result.get("alias_count", 0),
        "updated_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
    }
    _atomic_json(manifest_path, manifest)
    return {**result, "action": "updated"}


def open_readonly(path: Path | None = None) -> sqlite3.Connection:
    path = Path(path) if path is not None else _live("LITVAR2_DB")
    meta = database_metadata(path)
    if not meta.get("available"):
        raise LitVar2Error(f"LitVar2 database unavailable: {meta}")
    uri = f"file:{urllib.parse.quote(str(path.resolve()))}?mode=ro"
    conn = sqlite3.connect(uri, uri=True)
    conn.row_factory = sqlite3.Row
    return conn


def _rows_to_hits(rows: Iterable[sqlite3.Row]) -> dict[int, sqlite3.Row]:
    return {int(row["id"]): row for row in rows}


def _row_value(row: sqlite3.Row, key: str, default=""):
    try:
        return row[key]
    except (IndexError, KeyError):
        return default


def _json_string_list(raw) -> list[str]:
    try:
        values = json.loads(raw)
    except (TypeError, json.JSONDecodeError):
        return []
    if not isinstance(values, list):
        return []
    return list(dict.fromkeys(
        str(value).strip() for value in values if str(value).strip()
    ))


def _row_identifiers(row: sqlite3.Row) -> dict[str, object]:
    try:
        raw = json.loads(_row_value(row, "identifiers_json", ""))
    except (TypeError, json.JSONDecodeError):
        raw = {}
    if not isinstance(raw, dict):
        raw = {}
    rsids = list(dict.fromkeys(
        value for value in (
            normalize_rsid(item) for item in raw.get("rsids", [])
        ) if value
    ))
    genes = list(dict.fromkeys(
        value for value in (
            normalize_gene(item) for item in raw.get("genes", [])
        ) if value
    ))
    hgvs_values = list(dict.fromkeys(
        value for value in (
            normalize_hgvs_identity(item) for item in raw.get("hgvs", [])
        ) if value
    ))
    fallback_rsid = normalize_rsid(_row_value(row, "rsid", ""))
    fallback_gene = normalize_gene(_row_value(row, "primary_gene", ""))
    fallback_hgvs = normalize_hgvs_identity(_row_value(row, "preferred_hgvs", ""))
    if fallback_rsid and fallback_rsid not in rsids:
        rsids.append(fallback_rsid)
    if fallback_gene and fallback_gene not in genes:
        genes.append(fallback_gene)
    if fallback_hgvs and fallback_hgvs not in hgvs_values:
        hgvs_values.append(fallback_hgvs)
    if "primary_hgvs" in raw:
        primary = [
            value for value in (
                normalize_hgvs_identity(item) for item in raw.get("primary_hgvs") or []
            ) if value
        ]
    else:  # schema 1-2: only the preferred name is known to be LitVar2's own
        primary = [fallback_hgvs] if fallback_hgvs else []
    if not primary and fallback_hgvs:
        primary = [fallback_hgvs]
    display = str(raw.get("display") or "").strip() or str(
        _row_value(row, "preferred_hgvs", "") or ""
    )
    return {
        "rsids": rsids,
        "genes": genes,
        "hgvs": hgvs_values,
        "primary": primary,
        "display": display,
    }


def _row_pmids(row: sqlite3.Row) -> list[str]:
    values = _json_string_list(_row_value(row, "all_pmids_json", ""))
    if not values:
        values = _json_string_list(_row_value(row, "top_pmids_json", ""))
    return [value for value in values if value.isdigit()]


def _row_query(row: sqlite3.Row, match_method: str) -> str:
    if match_method == "rsid":
        return str(row["rsid"] or "")
    return " ".join(filter(None, (
        str(row["primary_gene"] or ""),
        str(row["preferred_hgvs"] or ""),
    )))


def _result_from_row(
    row: sqlite3.Row,
    *,
    dataset_date: str,
    match_method: str,
    query: str,
) -> dict[str, object]:
    all_pmids = _row_pmids(row)
    pmids = all_pmids[:5]
    litvar_id = str(row["litvar_id"])
    query_text = query or str(row["rsid"] or row["preferred_hgvs"] or "")
    params = urllib.parse.urlencode({
        "variant": litvar_id,
        "query": query_text,
    })
    return {
        "status": "hit",
        "litvar_id": litvar_id,
        "rsid": str(row["rsid"] or ""),
        "gene": str(row["primary_gene"] or ""),
        "hgvs": str(row["preferred_hgvs"] or ""),
        "name": str(_row_identifiers(row)["display"] or ""),
        "pmids_count": max(_to_int(row["pmids_count"]), len(all_pmids)),
        "pmids": pmids,
        "dataset_date": dataset_date,
        "match_method": match_method,
        "url": f"https://www.ncbi.nlm.nih.gov/research/litvar2/docsum?{params}",
    }


def _merged_result_from_rows(
    rows: list[sqlite3.Row],
    *,
    dataset_date: str,
    match_method: str,
    query_ids: frozenset[str] = frozenset(),
) -> dict[str, object]:
    ranked = sorted(
        rows,
        key=lambda row: (
            -_to_int(row["pmids_count"]),
            -len(_row_pmids(row)),
            -int(bool(_CLINGEN_CA_RE.search(str(row["litvar_id"] or "")))),
            int(row["id"]),
        ),
    )
    representative = ranked[0]
    merged_pmids: list[str] = []
    seen_pmids: set[str] = set()
    source_records: list[dict[str, object]] = []
    pmids_complete = True
    for row in ranked:
        row_pmids = _row_pmids(row)
        source_count = max(_to_int(row["pmids_count"]), len(row_pmids))
        if len(row_pmids) < source_count:
            pmids_complete = False
        for pmid in row_pmids:
            if pmid not in seen_pmids:
                seen_pmids.add(pmid)
                merged_pmids.append(pmid)
        source_result = _result_from_row(
            row,
            dataset_date=dataset_date,
            match_method=match_method,
            query=_row_query(row, match_method),
        )
        source_records.append({
            "litvar_id": source_result["litvar_id"],
            "pmids_count": source_result["pmids_count"],
            "url": source_result["url"],
        })

    result = _result_from_row(
        representative,
        dataset_date=dataset_date,
        match_method=match_method,
        query=_row_query(representative, match_method),
    )
    # Name shown on the card: the record whose own name matches the queried
    # variant, otherwise the representative's.
    for row in ranked:
        ids = _row_identifiers(row)
        if query_ids and set(ids["primary"]) & query_ids and ids["display"]:
            result["name"] = ids["display"]
            break
    max_source_count = max(
        (_to_int(record["pmids_count"]) for record in source_records),
        default=0,
    )
    result.update({
        "pmids": merged_pmids[:5],
        "pmids_count": (
            len(merged_pmids)
            if pmids_complete
            else max(len(merged_pmids), max_source_count)
        ),
        "merged_record_count": len(rows),
        "source_records": source_records,
    })
    return result


# ---------------------------------------------------------------------------
# Lookup
#
# LitVar2 keeps one umbrella record per rsID (``litvar@rsN##``, PMIDs of every
# allele at that position) plus one record per ClinGen allele
# (``litvar@CAn#rsN##``) and rsID-less text-mined records.  A lookup therefore
# resolves "units": an allele record, or the umbrella when the rsID has only
# one allele.  Different rsIDs are never merged; an rsID with several alleles
# is narrowed to the allele whose LitVar2 name equals the queried HGVS.
#
# Match levels: 2 = a LitVar2 main name equals a queried HGVS, 1 = only a
# text-mined synonym does, 0 = no name agrees.


def _match_level(rows: Iterable[sqlite3.Row], query_ids: frozenset[str]) -> int:
    level = 0
    for row in rows:
        ids = _row_identifiers(row)
        if set(ids["primary"]) & query_ids:
            return 2
        if set(ids["hgvs"]) & query_ids:
            level = 1
    return level


def _different_allele(rows: Iterable[sqlite3.Row], query_ids: frozenset[str]) -> bool:
    """True when a record's main name is a substitution at the queried site
    with another change (C.799C>G for a C.799C>T query)."""
    query_sites = {}
    for value in query_ids:
        site = _allele_site(value)
        if site:
            query_sites.setdefault(site[0], set()).add(site[1])
    if not query_sites:
        return False
    for row in rows:
        for value in _row_identifiers(row)["primary"]:
            site = _allele_site(value)
            if site and site[0] in query_sites and site[1] not in query_sites[site[0]]:
                return True
    return False


def _row_unit_key(row: sqlite3.Row) -> str:
    litvar_id = str(row["litvar_id"] or "")
    ca = _CLINGEN_CA_RE.findall(litvar_id)
    if ca:
        return "ca:" + ca[0].upper()
    return "id:" + litvar_id


def _rsid_candidates(
    rows: list[sqlite3.Row],
    query_ids: frozenset[str],
) -> list[tuple[int, list[sqlite3.Row]]]:
    """Candidate (level, rows) units for all records sharing one rsID."""
    umbrella = [row for row in rows if _RS_LEVEL_ID_RE.match(str(row["litvar_id"] or ""))]
    units: dict[str, list[sqlite3.Row]] = {}
    for row in rows:
        if row in umbrella:
            continue
        units.setdefault(_row_unit_key(row), []).append(row)
    if len(units) <= 1:
        merged = umbrella + next(iter(units.values()), [])
        scored = [(_match_level(merged, query_ids), merged)]
    else:
        scored = [(_match_level(unit, query_ids), unit) for unit in units.values()]
        best = max(level for level, _unit in scored)
        if best == 0 and umbrella:
            # No allele record matches; the umbrella (every allele's PMIDs)
            # stands in only if its own name is not another allele.
            umbrella_level = _match_level(umbrella, query_ids)
            if umbrella_level:
                scored = [(umbrella_level, umbrella)]
    # A record named after another allele at the same site (C.799C>G for a
    # C.799C>T query) is not this variant, even if a synonym matched.
    return [
        (level, unit) for level, unit in scored
        if level == 2 or not _different_allele(unit, query_ids)
    ]


def _choose(
    candidates: list[tuple[int, list[sqlite3.Row]]],
    extra: dict[int, list[sqlite3.Row]] | None = None,
) -> tuple[int, list[list[sqlite3.Row]]]:
    """Keep the best-level candidates; merge rsID-less rows of that level."""
    extra = extra or {}
    levels = [level for level, _rows in candidates] + list(extra)
    if not levels:
        return 0, []
    best = max(levels)
    chosen = [rows for level, rows in candidates if level == best]
    loose = extra.get(best, [])
    if loose:
        if len(chosen) == 1:
            chosen = [chosen[0] + [row for row in loose if row not in chosen[0]]]
        elif not chosen:
            chosen = [loose]
        else:
            chosen = chosen + [loose]
    return best, chosen


def _finish(
    level: int,
    groups: list[list[sqlite3.Row]],
    *,
    dataset_date: str,
    match_method: str,
    query_ids: frozenset[str],
) -> dict[str, object]:
    candidates = [
        _merged_result_from_rows(
            rows,
            dataset_date=dataset_date,
            match_method=match_method,
            query_ids=query_ids,
        )
        for rows in groups
    ]
    if len(candidates) == 1:
        result = candidates[0]
        note = ""
        if match_method == "rsid" and level == 0 and query_ids:
            note = NOTE_NAME_DIFFERS
        elif match_method == "gene_hgvs" and level == 1:
            note = NOTE_SYNONYM
        result["match_note"] = note
        return result
    return {
        "status": "ambiguous",
        "dataset_date": dataset_date,
        "match_method": match_method,
        "candidates": candidates,
    }


def query_identifiers(rows: Iterable[dict]) -> dict[str, list]:
    """LitVar2 query identifiers for the transcript rows of one variant.

    rsIDs come from every row.  Gene + HGVS pairs come from the MANE rows
    (MANE Select / Plus Clinical), else the canonical rows, else every row;
    each HGVS is paired with its own row's gene.  Synonymous protein names
    (p.=, p.Arg12=) and empty values are skipped."""
    rows = [row for row in rows if isinstance(row, dict)]
    rsids: list[str] = []
    for row in rows:
        for rsid in _RSID_RE.findall(str(row.get("RS_ID") or "")):
            rsid = f"rs{rsid}"
            if rsid not in rsids:
                rsids.append(rsid)

    def kind(row: dict) -> str:
        return str(row.get("TRANSCRIPT_TYPE") or "").strip().upper()

    chosen = [row for row in rows if kind(row) in {"MANE_SELECT", "MANE_PLUS_CLINICAL"}]
    if not chosen:
        chosen = [row for row in rows if kind(row) == "CANONICAL"]
    if not chosen:
        chosen = rows
    pairs: list[tuple[str, str]] = []
    for row in chosen:
        gene = normalize_gene(row.get("GENE") or "")
        if not gene or gene in {".", "-"}:
            continue
        for field in ("HGVS_C", "HGVS_P"):
            value = str(row.get(field) or "").strip()
            if not value or value in {".", "-"} or "=" in value:
                continue
            if not _looks_hgvs(value):
                continue
            pair = (gene, value)
            if pair not in pairs:
                pairs.append(pair)
    return {"rsids": rsids, "pairs": pairs}


def lookup_variant(
    conn: sqlite3.Connection,
    *,
    rsids: Iterable[str] = (),
    genes: Iterable[str] = (),
    hgvs_values: Iterable[str] = (),
    pairs: Iterable[tuple[str, str]] | None = None,
) -> dict[str, object]:
    """Resolve one genomic variant conservatively against the local index.

    ``pairs`` are (gene, HGVS) from the same transcript row; when omitted the
    legacy ``genes`` x ``hgvs_values`` cross product is used."""
    meta = _database_meta(conn)
    dataset_date = meta.get("dataset_date", "")
    if pairs is None:
        normalized_genes = list(dict.fromkeys(
            value for value in (normalize_gene(raw) for raw in genes) if value
        ))
        values = [str(raw or "").strip() for raw in hgvs_values if str(raw or "").strip()]
        pair_list = [(gene, value) for gene in normalized_genes for value in values]
    else:
        pair_list = [
            (normalize_gene(gene), str(value or "").strip())
            for gene, value in pairs
            if normalize_gene(gene) and str(value or "").strip()
        ]
    query_ids = frozenset(
        identity for identity in (
            normalize_hgvs_identity(value) for _gene, value in pair_list
        ) if identity
    )

    normalized_rsids = list(dict.fromkeys(
        value for value in (normalize_rsid(raw) for raw in rsids) if value
    ))
    rs_candidates: list[tuple[int, list[sqlite3.Row]]] = []
    for rsid in normalized_rsids:
        rows = conn.execute(
            "SELECT * FROM variants WHERE rsid = ? ORDER BY id",
            (rsid,),
        ).fetchall()
        if not rows:
            continue
        rs_candidates.extend(_rsid_candidates(rows, query_ids))
    if rs_candidates:
        level, groups = _choose(rs_candidates)
        return _finish(
            level,
            groups,
            dataset_date=dataset_date,
            match_method="rsid",
            query_ids=query_ids,
        )

    alias_hits: dict[int, tuple[sqlite3.Row, int]] = {}
    has_source = "source" in {
        str(row[1]) for row in conn.execute("PRAGMA table_info(hgvs_aliases)")
    }
    for gene, value in pair_list:
        forms = hgvs_query_forms(value)
        if not forms:
            continue
        marks = ",".join("?" for _ in forms)
        source_sql = "a.source" if has_source else "1"
        rows = conn.execute(
            f"SELECT v.*, {source_sql} AS alias_source FROM hgvs_aliases a "
            "JOIN variants v ON v.id = a.variant_id "
            f"WHERE a.gene = ? AND a.hgvs IN ({marks}) ORDER BY v.id",
            (gene, *forms),
        ).fetchall()
        for row in rows:
            source = int(row["alias_source"] or ALIAS_PRIMARY)
            previous = alias_hits.get(int(row["id"]))
            if previous is None or source < previous[1]:
                alias_hits[int(row["id"])] = (row, source)
    if not alias_hits:
        return {
            "status": "no_match",
            "dataset_date": dataset_date,
            "match_method": "gene_hgvs" if pair_list else "",
        }

    gene_candidates: list[tuple[int, list[sqlite3.Row]]] = []
    loose: dict[int, list[sqlite3.Row]] = {}
    seen_rsids: set[str] = set()
    for row, source in sorted(alias_hits.values(), key=lambda item: int(item[0]["id"])):
        rsid = str(row["rsid"] or "")
        if rsid:
            if rsid in seen_rsids:
                continue
            seen_rsids.add(rsid)
            group = conn.execute(
                "SELECT * FROM variants WHERE rsid = ? ORDER BY id",
                (rsid,),
            ).fetchall()
            for level, unit in _rsid_candidates(group, query_ids):
                if level:
                    gene_candidates.append((level, unit))
            continue
        level = max(
            ALIAS_PRIMARY + 1 - source,  # alias source 1 -> level 2, 2 -> 1
            _match_level([row], query_ids),
        )
        loose.setdefault(level, []).append(row)
    level, groups = _choose(gene_candidates, loose)
    if not groups:
        return {
            "status": "no_match",
            "dataset_date": dataset_date,
            "match_method": "gene_hgvs",
        }
    return _finish(
        level,
        groups,
        dataset_date=dataset_date,
        match_method="gene_hgvs",
        query_ids=query_ids,
    )
