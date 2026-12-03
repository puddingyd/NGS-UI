#!/usr/bin/env python3
"""Move custom gene panels created in the UI out of the repo checkout.

Before 2026-12, "產生 phenotype.txt" wrote new panels into the repo
(phenotype_data/custom_panels/{name}.txt, untracked) and appended a row to the
tracked panel_metadata.tsv.  The service now writes them to
NGS_UI_HOME/custom_panels/ (config.USER_CUSTOM_PANELS_DIR) and reads both
directories, so each host may run its own checkout.

This script moves what the UI created:
  * untracked *.txt in phenotype_data/custom_panels/ → DEST/{name}.txt
  * panel_metadata.tsv rows that are not in the committed version → DEST/panel_metadata.tsv
  * committed rows that were edited in the checkout (e.g. a source or report
    name changed on the server) → DEST/panel_metadata.tsv as well; rows there
    override the repo's, so reports keep the edited names
  then restores the committed panel_metadata.tsv.

Default is a dry run; --apply makes the change.  Safe while the service runs
(it reads both directories; until the source copy is removed a panel is simply
found twice).  Run it after `git pull`, from the checkout the service uses.

    python3 scripts/move_user_custom_panels.py            # preview
    python3 scripts/move_user_custom_panels.py --apply
"""
from __future__ import annotations

import argparse
import csv
import filecmp
import io
import os
import shutil
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
REL_DIR = "phenotype_data/custom_panels"
METADATA = "panel_metadata.tsv"
FIELDS = ("panel_name", "source", "output_name")


def default_dest() -> Path:
    home = os.environ.get("NGS_UI_HOME")
    if home:
        return Path(home) / "custom_panels"
    if REPO.name == "NGS-UI" and REPO.parent.name == "NGS_UI":
        return REPO.parent / "custom_panels"
    sys.exit("ERROR: set NGS_UI_HOME or pass --dest")


def git(repo: Path, *args: str) -> str:
    return subprocess.run(["git", "-C", str(repo), *args], check=True,
                          capture_output=True, text=True).stdout


def read_rows(text: str) -> list[dict[str, str]]:
    return [{k: (row.get(k) or "") for k in FIELDS}
            for row in csv.DictReader(io.StringIO(text.lstrip("﻿")), delimiter="\t")
            if (row.get("panel_name") or "").strip()]


def plan(repo: Path, dest: Path) -> dict:
    src_dir = repo / REL_DIR
    untracked = git(repo, "ls-files", "--others", "--exclude-standard", "-z", "--", REL_DIR)
    files = sorted(repo / p for p in untracked.split("\0") if p.endswith(".txt"))
    modified = [p for p in git(repo, "diff", "--name-only", "HEAD", "--", REL_DIR).split()
                if p.endswith(".txt")]
    meta_path = src_dir / METADATA
    committed = read_rows(git(repo, "show", f"HEAD:{REL_DIR}/{METADATA}"))
    current = read_rows(meta_path.read_text(encoding="utf-8")) if meta_path.is_file() else []
    committed_by_name = {r["panel_name"]: r for r in committed}
    rows, changed = [], []
    for row in current:
        known = committed_by_name.get(row["panel_name"])
        if known is None:
            rows.append(row)
        elif known != row:
            changed.append((known, row))
    dest_meta = dest / METADATA
    existing = {r["panel_name"]: r for r in read_rows(dest_meta.read_text(encoding="utf-8"))} \
        if dest_meta.is_file() else {}
    conflicts = [f.name for f in files
                 if (dest / f.name).exists() and not filecmp.cmp(f, dest / f.name, shallow=False)]
    conflicts += [f"panel_metadata.tsv: {r['panel_name']}" for r in
                  rows + [edited for _, edited in changed]
                  if r["panel_name"] in existing and existing[r["panel_name"]] != r]
    return {"src_dir": src_dir, "files": files, "rows": rows, "existing": existing,
            "modified": modified, "changed": changed, "conflicts": conflicts}


def apply(repo: Path, dest: Path, p: dict) -> None:
    dest.mkdir(parents=True, exist_ok=True)
    try:
        os.chmod(dest, 0o2775)
    except OSError:
        pass
    for f in p["files"]:
        target = dest / f.name
        if not target.exists():
            tmp = target.with_name(f".{target.name}.tmp")
            shutil.copy2(f, tmp)
            os.replace(tmp, target)
    new_rows = [r for r in p["rows"] + [edited for _, edited in p["changed"]]
                if r["panel_name"] not in p["existing"]]
    if new_rows:
        meta = dest / METADATA
        empty = not meta.is_file() or meta.stat().st_size == 0
        needs_newline = not empty and meta.read_bytes()[-1:] not in (b"\n", b"\r")
        with meta.open("a", encoding="utf-8", newline="") as handle:
            if needs_newline:
                handle.write("\n")
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            if empty:
                writer.writerow(FIELDS)
            for row in new_rows:
                writer.writerow([row[k] for k in FIELDS])
    for f in p["files"]:                      # verified copy → remove from the repo
        if filecmp.cmp(f, dest / f.name, shallow=False):
            f.unlink()
    if p["rows"] or p["changed"]:
        git(repo, "checkout", "HEAD", "--", f"{REL_DIR}/{METADATA}")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--repo", type=Path, default=REPO)
    ap.add_argument("--dest", type=Path, help="default: $NGS_UI_HOME/custom_panels")
    ap.add_argument("--apply", action="store_true")
    args = ap.parse_args()
    dest = args.dest or default_dest()
    p = plan(args.repo, dest)
    print(f"repo panels: {p['src_dir']}")
    print(f"destination: {dest}")
    print(f"UI-created panel files: {len(p['files'])}")
    for f in p["files"]:
        print(f"   {f.name}")
    print(f"metadata rows to move: {len(p['rows'])} new, {len(p['changed'])} edited "
          f"(edited rows override the repo's)")
    if p["changed"]:
        print("edited rows (committed → checkout):")
        for known, edited in p["changed"]:
            diffs = [f"{k}: {known[k]!r} → {edited[k]!r}" for k in FIELDS[1:] if known[k] != edited[k]]
            print(f"   {edited['panel_name']}: " + "; ".join(diffs))
    problems = []
    if p["modified"]:
        problems.append("committed panel files changed in the checkout (not moved): " + ", ".join(p["modified"]))
    if p["conflicts"]:
        problems.append("destination already has a different file: " + ", ".join(p["conflicts"]))
    for line in problems:
        print("PROBLEM: " + line)
    if problems:
        print("Nothing changed; resolve the problems above first.")
        return 1
    if not p["files"] and not p["rows"] and not p["changed"]:
        print("Nothing to move.")
        return 0
    if not args.apply:
        print("Preview only. Run again with --apply.")
        return 0
    apply(args.repo, dest, p)
    left = plan(args.repo, dest)
    print(f"Moved. Left in the repo: {len(left['files'])} files, {len(left['rows'])} metadata rows.")
    return 0 if not left["files"] and not left["rows"] and not left["changed"] else 1


if __name__ == "__main__":
    sys.exit(main())
