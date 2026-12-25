#!/usr/bin/env python3
"""Build scripts/pgx_compare/pharmcat_site_alleles.json from PharmCAT.

For every gene PharmCAT 3.2.0 calls from a VCF, every defined position (VCF
coordinates, GRCh38) with its rsID, REF, ALTs and the named alleles that carry
each ALT.  Used by dragen_site_frequency.py so the server run needs no
internet access.

    python3 scripts/pgx_compare/build_pharmcat_site_alleles.py [--tag v3.2.0] [--dir LOCAL_DIR]

--dir reads {GENE}_translation.json (or {GENE}.json) from a local directory
instead of GitHub.
"""
from __future__ import annotations

import argparse
import json
import urllib.request
from pathlib import Path

BASE = ("https://raw.githubusercontent.com/PharmGKB/PharmCAT/{tag}/src/main/resources/"
        "org/pharmgkb/pharmcat/definition/alleles/{gene}_translation.json")
GENES = ["ABCG2", "CACNA1S", "CFTR", "CYP2B6", "CYP2C19", "CYP2C9", "CYP2D6", "CYP3A4", "CYP3A5",
         "CYP4F2", "DPYD", "F2", "F5", "G6PD", "IFNL3", "NAT2", "NUDT15", "RYR1", "SLCO1B1", "TPMT",
         "UGT1A1", "VKORC1"]
OUT = Path(__file__).resolve().parent / "pharmcat_site_alleles.json"


def load(gene: str, tag: str, local: str | None) -> dict:
    if local:
        for name in (f"{gene}_translation.json", f"{gene}.json"):
            path = Path(local) / name
            if path.is_file():
                return json.loads(path.read_text())
        raise SystemExit(f"找不到 {gene} 的定義檔")
    with urllib.request.urlopen(BASE.format(tag=tag, gene=gene), timeout=60) as fh:  # noqa: S310
        return json.loads(fh.read())


def build_gene(data: dict) -> dict:
    variants = data["variants"]
    named = data["namedAlleles"]
    reference = next((a for a in named if a.get("reference")), named[0])
    sites = []
    for i, v in enumerate(variants):
        vcf_map = v.get("cpicToVcfAlleleMap") or {}
        carriers: dict[str, list[str]] = {}
        for a in named:
            val = a["alleles"][i]
            if val is None:
                continue
            vcf = vcf_map.get(val)
            if vcf is None or vcf == v["ref"]:
                if vcf is None and val != reference["alleles"][i]:
                    carriers.setdefault("?", []).append(a["name"])
                continue
            carriers.setdefault(vcf, []).append(a["name"])
        sites.append({"chrom": v["chromosome"], "pos": int(v["position"]), "rsid": v.get("rsid") or "",
                      "hgvs": v.get("chromosomeHgvsName") or "", "ref": v["ref"],
                      "alts": list(v.get("alts") or []), "alleles": carriers})
    return {"version": data.get("version"), "chromosome": data.get("chromosome"), "sites": sites}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tag", default="v3.2.0")
    ap.add_argument("--dir", default=None)
    ap.add_argument("--out", default=str(OUT))
    args = ap.parse_args(argv)
    genes = {g: build_gene(load(g, args.tag, args.dir)) for g in GENES}
    versions = sorted({g["version"] for g in genes.values()})
    out = {"source": f"PharmCAT {args.tag} definition/alleles/*_translation.json",
           "definition_version": versions[0] if len(versions) == 1 else versions, "genes": genes}
    Path(args.out).write_text(json.dumps(out, ensure_ascii=False, separators=(",", ":")) + "\n")
    print(f"{args.out}: {sum(len(g['sites']) for g in genes.values())} 個位置，{len(genes)} 個基因")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
