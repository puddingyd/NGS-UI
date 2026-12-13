#!/usr/bin/env python3
"""Build backend/app/services/cyp2d6_definitions.json from PharmCAT.

Reads PharmCAT CYP2D6_translation.json (allele definitions) and
phenotype/CYP2D6.json (activity values) from the PharmCAT GitHub tag (default
v3.2.0, definition version 2026-02-09-10-28) or from local files, and writes a
compact table used by app.services.cyp2d6_evidence:

* variants: position, rsid, ref, alts (VCF style, GRCh38);
* alleles: for every named allele, the positions where it differs from the
  genome reference ("1" + alt, or "?" for IUPAC ambiguity codes);
  positions not listed are reference.  Unspecified positions take the *1 value;
* activity: PharmCAT activity values (strings, "n/a" = unknown function).

    python3 scripts/pgx_compare/build_cyp2d6_definitions.py [--tag v3.2.0]
        [--translation FILE --phenotype FILE] [--out FILE]
"""
from __future__ import annotations

import argparse
import json
import sys
import urllib.request
from pathlib import Path

BASE = "https://raw.githubusercontent.com/PharmGKB/PharmCAT/{tag}/src/main/resources/org/pharmgkb/pharmcat/"
TRANSLATION = "definition/alleles/CYP2D6_translation.json"
PHENOTYPE = "phenotype/CYP2D6.json"
OUT = Path(__file__).resolve().parents[2] / "backend/app/services/cyp2d6_definitions.json"


def load(path: str | None, url: str) -> dict:
    if path:
        return json.loads(Path(path).read_text())
    with urllib.request.urlopen(url, timeout=60) as fh:  # noqa: S310 - fixed GitHub URL
        return json.loads(fh.read())


def build(translation: dict, phenotype: dict, tag: str) -> dict:
    variants = translation["variants"]
    named = {a["name"]: a for a in translation["namedAlleles"]}
    star1 = named["*1"]["alleles"]
    out_vars = []
    for v in variants:
        out_vars.append({"pos": int(v["position"]), "rsid": v.get("rsid"),
                         "ref": v["ref"], "alts": list(v.get("alts") or [])})
    alleles = {}
    for name, a in named.items():
        diffs = {}
        for i, val in enumerate(a["alleles"]):
            if val is None:
                val = star1[i]
            v = variants[i]
            if val == v["ref"]:
                continue
            diffs[str(v["position"])] = val if val in (v.get("alts") or []) else "?"
        alleles[name] = diffs
    activity = {}
    for a in phenotype.get("namedAlleles") or []:
        activity[a["name"]] = a.get("activityValue")
    return {
        "source": f"PharmCAT {tag}",
        "definition_version": translation.get("version"),
        "phenotype_version": phenotype.get("version"),
        "build": translation.get("genomeBuild"),
        "chromosome": translation.get("chromosome"),
        "variants": out_vars,
        "alleles": alleles,
        "activity": activity,
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--tag", default="v3.2.0")
    ap.add_argument("--translation")
    ap.add_argument("--phenotype")
    ap.add_argument("--out", default=str(OUT))
    args = ap.parse_args()
    base = BASE.format(tag=args.tag)
    data = build(load(args.translation, base + TRANSLATION),
                 load(args.phenotype, base + PHENOTYPE), args.tag)
    Path(args.out).write_text(json.dumps(data, ensure_ascii=False, sort_keys=True, indent=1) + "\n")
    print(f"{args.out}: {len(data['alleles'])} alleles, {len(data['variants'])} positions, "
          f"definitions {data['definition_version']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
