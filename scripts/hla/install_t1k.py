#!/usr/bin/env python3
"""Install what the HLA card needs besides OptiType: the T1K image and an
IPD-IMGT/HLA reference (standard library only; needs apptainer and internet,
so run it on DGM; DGX gets both through the daily reference sync).

  python3 scripts/hla/install_t1k.py                 show what is there / would be done
  python3 scripts/hla/install_t1k.py --install       install (about 5 minutes)
  python3 scripts/hla/install_t1k.py --install --release 3650 --force   another IMGT release

Writes only ngs_ui/containers/t1k_1.0.10.sif and ngs_ui/hla/.  Existing files
are replaced only after the new ones passed a self-test on simulated reads.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import random
import re
import shutil
import subprocess
import sys
import tempfile
import time
import urllib.request
import zipfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "backend" / "app"))
import default_paths  # noqa: E402

VERSION = "1.0.10"
BUILD = f"{VERSION}--h5814d7d_0"
IMAGE = f"t1k_{VERSION}.sif"
DOCKER = f"docker://quay.io/biocontainers/t1k:{BUILD}"
DEPOT = f"https://depot.galaxyproject.org/singularity/t1k:{BUILD}"
HLA_URL = "https://raw.githubusercontent.com/ANHIG/IMGTHLA/{release}/hla.dat.zip"
RELEASE = "3650"
# Two complete haplotypes; DRB4 and DRB5 are carried by one of them each.
TEST = {"HLA-A": ("A*02:01", "A*11:01"), "HLA-B": ("B*40:01", "B*58:01"), "HLA-C": ("C*03:02", "C*07:02"),
        "HLA-DRB1": ("DRB1*04:05", "DRB1*15:01"), "HLA-DRB4": ("DRB4*01:03",), "HLA-DRB5": ("DRB5*01:01",),
        "HLA-DQA1": ("DQA1*01:02", "DQA1*03:03"), "HLA-DQB1": ("DQB1*04:01", "DQB1*06:02"),
        "HLA-DPA1": ("DPA1*01:03", "DPA1*02:02"), "HLA-DPB1": ("DPB1*02:01", "DPB1*05:01")}


def say(text: str) -> None:
    print(text, flush=True)


def run(argv: list, **kw) -> None:
    say("$ " + " ".join(map(str, argv)))
    subprocess.run([str(a) for a in argv], check=True, stdin=subprocess.DEVNULL, **kw)


def download(url: str, target: Path) -> None:
    say(f"下載 {url}")
    with urllib.request.urlopen(url, timeout=120) as response, target.open("wb") as out:
        shutil.copyfileobj(response, out, 1 << 20)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while block := handle.read(1 << 22):
            digest.update(block)
    return digest.hexdigest()


def exec_image(image: Path, work: Path, script: str) -> None:
    run(["apptainer", "exec", "--cleanenv", "--no-home", "--bind", work, image,
         "bash", "-c", f"set -euo pipefail\ncd '{work}'\n{script}"])


def simulate(fasta: Path, prefix: Path, depth: float = 15, length: int = 150) -> None:
    """Paired reads from the TEST alleles, 0.2% errors, fixed seed."""
    wanted = {f"HLA-{a}": None for pair in TEST.values() for a in pair}
    keep, name = {}, None
    with fasta.open() as handle:
        for line in handle:
            if line.startswith(">"):
                full = line[1:].split()[0]
                name = next((w for w, seq in wanted.items()
                             if seq is None and (full == w or full.startswith(w + ":"))), None)
                if name:
                    wanted[name] = full
                    keep[name] = []
            elif name:
                keep[name].append(line.strip())
    missing = [w for w, seq in wanted.items() if seq is None]
    if missing:
        raise SystemExit("ERROR: HLA 資料庫缺少測試用 allele：" + "、".join(missing))
    rng, complement, count = random.Random(7), str.maketrans("ACGTN", "TGCAN"), 0
    with open(f"{prefix}_1.fq", "w") as r1, open(f"{prefix}_2.fq", "w") as r2:
        for parts in keep.values():
            seq = "".join(parts)
            for _ in range(int(depth * len(seq) / (2 * length))):
                size = min(len(seq), max(length, int(rng.gauss(350, 50))))
                start = rng.randint(0, len(seq) - size)
                piece = seq[start:start + size]
                mates = [piece[:length], piece[-length:].translate(complement)[::-1]]
                if rng.random() < .5:
                    mates.reverse()
                count += 1
                for handle, read in zip((r1, r2), mates):
                    read = "".join(rng.choice("ACGT") if rng.random() < .002 else c for c in read)
                    handle.write(f"@r{count}\n{read}\n+\n{'I' * len(read)}\n")


def self_test(image: Path, fasta: Path, work: Path) -> None:
    say("自我測試：用模擬 reads 分型…")
    simulate(fasta, work / "test")
    exec_image(image, work, f"run-t1k -1 test_1.fq -2 test_2.fq -f '{fasta}' --preset hla-wgs "
                            f"-t {min(8, os.cpu_count() or 1)} -o test --od '{work}/test_out' --skipPostAnalysis")
    called = {}
    for line in (work / "test_out" / "test_genotype.tsv").read_text().splitlines():
        f = line.split("\t")
        called[f[0]] = {m.group(0) for name, quality in ((f[2], f[4]), (f[5], f[7])) if int(float(quality)) > 0
                        for m in [re.match(r"[A-Z0-9]+\*\d+:\d+", name.removeprefix("HLA-"))] if m}
    wrong = [f"{gene}: 預期 {'/'.join(sorted(expected))}，得到 {'/'.join(sorted(called.get(gene, set()))) or '無'}"
             for gene, expected in TEST.items() if called.get(gene) != set(expected)]
    if wrong:
        raise SystemExit("ERROR: 自我測試不符，沒有安裝：\n  " + "\n  ".join(wrong))
    say(f"自我測試通過：{len(TEST)} 個基因全部正確")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--install", action="store_true", help="download, build, test and install")
    parser.add_argument("--release", default=RELEASE, help="IPD-IMGT/HLA GitHub branch, e.g. 3650 or Latest (default %(default)s)")
    parser.add_argument("--image", type=Path, help="use this T1K .sif instead of downloading it")
    parser.add_argument("--hla-dat", type=Path, help="use this hla.dat instead of downloading it")
    parser.add_argument("--force", action="store_true", help="replace what is already installed")
    args = parser.parse_args()
    if not re.fullmatch(r"\d{4}|Latest", args.release):
        parser.error("--release 必須是四位數（例如 3650）或 Latest")

    containers, target = default_paths.containers_dir(), default_paths.biotools_dir() / "hla"
    image, fasta = containers / IMAGE, target / "hla_dna_seq.fa"
    optitype = default_paths.container("optitype_1.3.5.sif")
    manifest = target / "manifest.json"
    release = json.loads(manifest.read_text()).get("imgt_release", "") if manifest.is_file() else ""
    say(f"OptiType 容器   {'有' if optitype.is_file() else '沒有'}  {optitype}")
    say(f"T1K 容器        {'有' if image.is_file() else '沒有'}  {image}")
    say(f"HLA 資料庫      {'有' if fasta.is_file() else '沒有'}  {fasta}" + (f"（IPD-IMGT/HLA {release}）" if release else ""))
    if not args.install:
        say("以上只是檢查；要安裝請加 --install。")
        return 0
    need_image = args.force or not image.is_file()
    need_db = args.force or not fasta.is_file()
    if not (need_image or need_db):
        say("都已安裝，不需要做任何事（要重裝請加 --force）。")
        return 0
    if not shutil.which("apptainer"):
        raise SystemExit("ERROR: 找不到 apptainer")

    containers.mkdir(parents=True, exist_ok=True)
    target.mkdir(parents=True, exist_ok=True)
    os.umask(0o002)
    # Same filesystem as the destination, so the final step is a rename.
    with tempfile.TemporaryDirectory(prefix=".install-", suffix=".tmp", dir=target) as name:
        work = Path(name)
        new_image = image
        if need_image:
            new_image = work / IMAGE
            if args.image:
                shutil.copyfile(args.image, new_image)
            else:
                try:
                    run(["apptainer", "pull", new_image, DOCKER])
                except subprocess.CalledProcessError:
                    new_image.unlink(missing_ok=True)
                    say("從 quay.io 取得失敗，改用 Galaxy 的現成映像")
                    download(DEPOT, new_image)
        exec_image(new_image, work, "command -v run-t1k && command -v t1k-build.pl")
        new_fasta = fasta
        if need_db:
            dat = work / "hla.dat"
            if args.hla_dat:
                shutil.copyfile(args.hla_dat, dat)
            else:
                download(HLA_URL.format(release=args.release), work / "hla.dat.zip")
                with zipfile.ZipFile(work / "hla.dat.zip") as archive, dat.open("wb") as out:
                    member = next(n for n in archive.namelist() if n.rsplit("/", 1)[-1] == "hla.dat")
                    with archive.open(member) as handle:
                        shutil.copyfileobj(handle, out, 1 << 20)
            with dat.open(encoding="utf-8", errors="replace") as handle:
                found = re.search(r"IPD-IMGT/HLA Release Version ([0-9.]+[0-9])", handle.read(200_000))
            release = found.group(1) if found else args.release
            exec_image(new_image, work, "mkdir idx\nt1k-build.pl -d hla.dat -o idx --prefix hla")
            new_fasta = work / "idx" / "hla_dna_seq.fa"
        elif new_fasta.is_file():
            shutil.copyfile(fasta, work / "hla_dna_seq.fa")     # only `work` is bound
            new_fasta = work / "hla_dna_seq.fa"
        self_test(new_image, new_fasta, work)
        if need_image:
            os.replace(new_image, image)
            image.chmod(0o775)
        if need_db:
            os.replace(new_fasta, fasta)
        temporary = work / "manifest.json"
        temporary.write_text(json.dumps({
            "t1k": VERSION, "t1k_build": BUILD, "t1k_sha256": sha256(image), "imgt_release": release,
            "hla_dna_seq_sha256": sha256(fasta), "installed_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        }, indent=2) + "\n")
        os.replace(temporary, manifest)
    say(f"完成：T1K {VERSION}、IPD-IMGT/HLA {release}。不需要重啟服務，重新整理個案頁面即可。")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
