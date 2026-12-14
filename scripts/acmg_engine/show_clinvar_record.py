#!/usr/bin/env python3
"""Show why a ClinVar record's submissions do or do not count for PS4 / PM6 (read-only).

Streams the ClinVar VCV XML used by build_clinvar_cases.py until the given
Variation ID and prints, per submission (SCV): record status, the
submitter's classification, each ObservedIn sample (affected status,
origin, number of individuals, method type) and whether the submission
counted as affected cases, and the de novo report PM6 would use (sample
origin or the quoted sentence with its citations).  The record is cut out with awk first (only
decompression speed, usually a few minutes); without awk it falls back to
parsing the whole file in Python, which can take 30–60 minutes.

    "$NGS_UI_VENV_PYTHON" scripts/acmg_engine/show_clinvar_record.py 3363407
    "$NGS_UI_VENV_PYTHON" scripts/acmg_engine/show_clinvar_record.py 3363407 --xml /path/ClinVarVCVRelease_00-latest.xml.gz
"""
from __future__ import annotations

import argparse
import io
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "backend"))

from app import config  # noqa: E402
from app.services.acmg_engine import clinvar_cases as CC  # noqa: E402


def describe(record: dict | None, variation_id: str, methods) -> str:
    if record is None:
        return f"VariationID {variation_id}：這個 XML 裡沒有這筆紀錄（可能是 XML 之後才新增）"
    lines = [f"VariationID {record['variation_id']} {record['accession']} {record['name']}".rstrip(),
             f"受影響個案：研究方法 {', '.join(methods)}、樣本 AffectedStatus=yes、非 somatic、提交 current 且非 B/LB；"
             "另外 P/LP 提交未註明是否有症狀（同樣的研究方法）或引用文獻（任何方法，規則引擎再排除通用文獻）也列入"]
    for sub in record["submissions"]:
        counted = sub["counted_individuals"]
        ps4 = sub.get("ps4") or {}
        if counted and sub["usable"]:
            verdict = f"採計（{counted} 人）"
        elif ps4.get("kind") == "unknown":
            verdict = "採計（P/LP，未註明是否有症狀）"
        elif ps4.get("kind") == "cited":
            verdict = "列入（P/LP 引用文獻；若都是通用文獻則不採計）"
        else:
            verdict = "不採計"
        lines.append(f"  {sub['scv']}  {sub['submitter']}  分類 {sub['classification'] or '—'}  "
                     f"狀態 {sub['status'] or '—'}  → {verdict}")
        if not sub["usable"]:
            lines.append("    原因：提交不是 current 或分類為 B/LB")
        if sub.get("pmids"):
            lines.append(f"    引用文獻：PMID {', '.join(sub['pmids'])}")
        denovo = sub.get("denovo")
        if denovo:
            src = "、".join(x for x, on in ((f"樣本來源 de novo {denovo['origin']} 位", denovo["origin"]),
                                           ("文字", denovo["text"])) if on)
            keys = f"；文獻 {', '.join(denovo['keys'])}（相同文獻的提交者合併為一組）" if denovo["keys"] else ""
            lines.append(f"    de novo（PM6）：{src}{keys}")
            if denovo["text"]:
                lines.append(f"      「{denovo['snippet']}」")
        if not sub["observed_in"]:
            lines.append("    沒有 ObservedIn 樣本資料")
        for s in sub["observed_in"]:
            lines.append(f"    樣本：affected={s['affected'] or '—'}  origin={s['origin'] or '—'}  "
                         f"人數={s['individuals'] or '—'}  method={', '.join(m for m in s['methods'] if m) or '—'}")
    return "\n".join(lines)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("variation_id")
    ap.add_argument("--xml", type=Path, default=Path(config.ACMG_REFS_DIR) / "raw" / CC.XML_NAME)
    args = ap.parse_args(argv)
    if not args.xml.exists():
        print(f"找不到 {args.xml}", file=sys.stderr)
        return 1
    try:
        # fast path: cut the record out with awk (a few minutes), then parse only that
        block = CC.extract_record(args.xml, args.variation_id)
        record = None if block is None else CC.explain_record(
            io.BytesIO(b"<ClinVarVariationRelease>\n" + block + b"\n</ClinVarVariationRelease>\n"),
            args.variation_id)
    except (FileNotFoundError, ET.ParseError) as exc:
        print(f"（改用逐筆解析：{exc}）", file=sys.stderr)
        stream, proc = CC.open_xml(args.xml)
        try:
            record = CC.explain_record(stream, args.variation_id)
        finally:
            if proc is not None:
                proc.kill()
                proc.wait()
    print(describe(record, args.variation_id, CC.DEFAULT_METHODS))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
