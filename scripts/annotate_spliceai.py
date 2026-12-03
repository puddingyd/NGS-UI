#!/usr/bin/env python3
"""Backfill only SpliceAI onto a tertiary SNV working TSV.

dbNSFP annotation belongs to the v3.6 Nextflow pipeline.  This post-processing
step writes one derived column, ``SPLICEAI_MAX``, by reading Illumina's
precomputed SpliceAI files directly (``services/spliceai_lookup``).  Until
2026-12 it ran the VEP SpliceAI plugin, which only returns a score when the
file's 2019 gene symbol equals VEP's current symbol: renamed genes (histones
HIST1H4E→H4C5, C*orf*, KIAA*…) got no score.  The VEP options are still
accepted but unused.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "backend"))

from app.services import snv_review, spliceai_lookup  # noqa: E402
from app.services.parallel_tsv import fork_map  # noqa: E402

DEFAULT_REF_DIR = "/home/pipeline/reference/hg38"
DEFAULT_VEP_SIF = "/home/pipeline/nextflow_containers/vep_115.sif"
DEFAULT_NGS_UI_HOME = os.environ.get("NGS_UI_HOME") or str(Path.home() / "NGS_UI")
DEFAULT_SPLICEAI_SNV = (
    f"{DEFAULT_NGS_UI_HOME}/biotools/spliceai/"
    "spliceai_scores.raw.snv.hg38.vcf.gz"
)
DEFAULT_SPLICEAI_INDEL = (
    f"{DEFAULT_NGS_UI_HOME}/biotools/spliceai/"
    "spliceai_scores.raw.indel.hg38.vcf.gz"
)
TSV_COL_SPLICEAI = "SPLICEAI_MAX"


def _open_vcf(path: Path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else path.open("r")


def _normalize_chrom(chrom: str) -> str:
    value = str(chrom or "").strip()
    if value.lower().startswith("chr"):
        value = value[3:]
    if value.upper() in {"M", "MT"}:
        return "MT"
    return value.upper() if value.upper() in {"X", "Y"} else value


def tsv_to_sites(
    tsv_in: Path,
    vcf_out: Path,
    *,
    test_type: str,
    candidate_bed: snv_review.BedIndex | None,
) -> tuple[int, int]:
    """Write only variants retained by the authoritative final review rule."""
    rows, dropped_review = collect_sites(tsv_in, test_type=test_type, candidate_bed=candidate_bed)
    write_sites(rows, vcf_out)
    return len(rows), dropped_review


def write_sites(rows, vcf_out: Path) -> None:
    rows = sorted(set(rows), key=lambda row: (_normalize_chrom(row[0]), row[1], row[2], row[3]))
    with vcf_out.open("w", encoding="utf-8") as destination:
        destination.write("##fileformat=VCFv4.2\n")
        destination.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for chrom, pos, ref, alt in rows:
            destination.write(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\t.\t.\n")


def collect_sites(
    tsv_in: Path,
    *,
    test_type: str,
    candidate_bed: snv_review.BedIndex | None,
) -> tuple[list[tuple[str, int, str, str]], int]:
    """Unique (chrom, pos, ref, alt) sites kept by the final review rule."""
    sites, dropped_review = collect_site_genes(tsv_in, test_type=test_type, candidate_bed=candidate_bed)
    return list(sites), dropped_review


def collect_site_genes(
    tsv_in: Path,
    *,
    test_type: str,
    candidate_bed: snv_review.BedIndex | None,
) -> tuple[dict[tuple[str, int, str, str], set], int]:
    """Sites kept by the final review rule → gene symbols of their rows."""
    sites: dict[tuple[str, int, str, str], set] = {}
    dropped_review = 0
    with tsv_in.open("r", encoding="utf-8", newline="") as source:
        for row in csv.DictReader(source, delimiter="\t"):
            chrom, pos, ref, alt = (
                str(row.get(field) or "").strip()
                for field in ("CHROM", "POS", "REF", "ALT")
            )
            if not all((chrom, pos, ref, alt)) or "*" in {ref, alt}:
                continue
            try:
                numeric_pos = int(pos)
            except ValueError:
                continue
            key = (chrom, numeric_pos, ref, alt)
            gene = str(row.get("GENE") or "").strip()
            if key in sites:
                if gene:
                    sites[key].add(gene)
                continue
            if not snv_review.is_review_retained(
                row,
                test_type=test_type,
                bed=candidate_bed,
            ):
                dropped_review += 1
                continue
            sites[key] = {gene} if gene else set()
    return sites, dropped_review


def merge_into_tsv(
    in_tsv: Path,
    out_tsv: Path,
    annotations: dict[tuple[str, str, str, str], str],
) -> tuple[int, int]:
    overwriting = in_tsv.resolve() == out_tsv.resolve()
    target = Path(str(out_tsv) + ".tmp") if overwriting else out_tsv
    row_count = filled_count = 0
    with in_tsv.open("r", encoding="utf-8", newline="") as source:
        reader = csv.DictReader(source, delimiter="\t")
        fields = list(reader.fieldnames or [])
        if TSV_COL_SPLICEAI not in fields:
            fields.append(TSV_COL_SPLICEAI)
        with target.open("w", encoding="utf-8", newline="") as destination:
            writer = csv.DictWriter(
                destination,
                fieldnames=fields,
                delimiter="\t",
                extrasaction="ignore",
                lineterminator="\n",
            )
            writer.writeheader()
            for row in reader:
                row_count += 1
                key = tuple(
                    (row.get(name) or "").strip()
                    for name in ("CHROM", "POS", "REF", "ALT")
                )
                score = annotations.get(key)
                if score and not (row.get(TSV_COL_SPLICEAI) or "").strip():
                    row[TSV_COL_SPLICEAI] = score
                    filled_count += 1
                writer.writerow(row)
    if overwriting:
        os.replace(target, out_tsv)
    return row_count, filled_count


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tsv")
    parser.add_argument("--out-tsv")
    parser.add_argument("--batch-manifest",
                        help="JSON list of {tsv, test_type, sample}: one VEP run for all TSVs")
    parser.add_argument("--workdir")
    parser.add_argument("--ref-dir", default=DEFAULT_REF_DIR)
    parser.add_argument("--vep-sif", default=DEFAULT_VEP_SIF)
    parser.add_argument("--vep-cache")
    parser.add_argument("--ref-fasta")
    parser.add_argument("--fork", type=int, default=4)
    parser.add_argument("--test-type", choices=("WES", "WGS"), default="WES")
    parser.add_argument("--candidate-bed")
    parser.add_argument("--spliceai-snv", default=DEFAULT_SPLICEAI_SNV)
    parser.add_argument("--spliceai-indel", default=DEFAULT_SPLICEAI_INDEL)
    args = parser.parse_args()

    args.vep_cache = args.vep_cache or f"{args.ref_dir}/tertiary/vep_cache"
    args.ref_fasta = args.ref_fasta or f"{args.ref_dir}/Homo_sapiens_assembly38.fasta"
    if args.batch_manifest:
        if args.tsv or args.out_tsv:
            parser.error("--batch-manifest cannot be combined with --tsv/--out-tsv")
        raw = json.loads(Path(args.batch_manifest).read_text(encoding="utf-8"))
        items = [
            {
                "in": Path(entry["tsv"]).resolve(),
                "out": Path(entry["tsv"]).resolve(),
                "test_type": str(entry.get("test_type") or args.test_type).upper(),
                "label": str(entry.get("sample") or ""),
            }
            for entry in (raw.get("samples", raw) if isinstance(raw, dict) else raw)
        ]
    elif args.tsv:
        in_tsv = Path(args.tsv).resolve()
        items = [{
            "in": in_tsv,
            "out": Path(args.out_tsv).resolve() if args.out_tsv else in_tsv,
            "test_type": args.test_type,
            "label": "",
        }]
    else:
        parser.error("--tsv or --batch-manifest required")
    spliceai_snv = Path(args.spliceai_snv)
    spliceai_indel = Path(args.spliceai_indel)
    required = [
        *(item["in"] for item in items),
        spliceai_snv,
        Path(str(spliceai_snv) + ".tbi"),
        spliceai_indel,
        Path(str(spliceai_indel) + ".tbi"),
    ]
    missing = [str(path) for path in required if not path.is_file()]
    if missing:
        print("ERROR: required SpliceAI input not found: " + ", ".join(missing), file=sys.stderr)
        return 2

    candidate_bed = None
    if args.candidate_bed:
        bed_path = Path(args.candidate_bed).resolve()
        if not bed_path.is_file():
            print(f"ERROR: --candidate-bed not found: {bed_path}", file=sys.stderr)
            return 2
        candidate_bed = snv_review.load_candidate_bed(bed_path)
    else:
        candidate_bed = snv_review.load_candidate_bed()
    return annotate_items(items, args, candidate_bed=candidate_bed)


def annotate_items(items: list[dict], args: argparse.Namespace, *, candidate_bed) -> int:
    """Collect review sites from every TSV, look them up once, merge each TSV.

    SpliceAI is a per-site lookup, so one lookup of the union of sites yields
    the same score per site as one lookup per sample.
    """
    if args.workdir:
        workdir = Path(args.workdir)
        workdir.mkdir(parents=True, exist_ok=True)
        temp_context = None
    else:
        temp_context = tempfile.TemporaryDirectory(prefix="spliceai-")
        workdir = Path(temp_context.name)

    try:
        union: dict[tuple[str, int, str, str], set] = {}
        collected = fork_map(
            lambda item: collect_site_genes(item["in"], test_type=item["test_type"], candidate_bed=candidate_bed),
            items,
        )
        for item, (sites, dropped_review) in zip(items, collected):
            tag = f"{item['label']}: " if item["label"] else ""
            print(
                f"[spliceai] {tag}{len(sites)} final-review sites (review filtered {dropped_review})",
                file=sys.stderr,
            )
            for key, genes in sites.items():
                union.setdefault(key, set()).update(genes)
        if len(items) > 1:
            print(f"[spliceai] batch of {len(items)} TSVs → {len(union)} unique sites",
                  file=sys.stderr)
        if union:
            print(f"[spliceai] direct lookup of {len(union)} sites", file=sys.stderr)
            scores = spliceai_lookup.lookup(
                {(chrom, str(pos), ref, alt): genes for (chrom, pos, ref, alt), genes in union.items()},
                snv=Path(args.spliceai_snv), indel=Path(args.spliceai_indel),
                workdir=workdir,
            )
            annotations = {key: f"{score:.4f}" for key, score in scores.items()}
            print(f"[spliceai] scored {len(annotations)}/{len(union)} sites", file=sys.stderr)
        else:
            annotations = {}
        merged = fork_map(lambda item: merge_into_tsv(item["in"], item["out"], annotations), items)
        for item, (rows, filled) in zip(items, merged):
            tag = f"{item['label']}: " if item["label"] else ""
            print(f"[spliceai] {tag}backfilled {filled}/{rows} rows -> {item['out']}", file=sys.stderr)
    finally:
        if temp_context is not None:
            temp_context.cleanup()
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
