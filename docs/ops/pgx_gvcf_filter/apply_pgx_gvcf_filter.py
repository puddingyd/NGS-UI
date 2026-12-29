#!/usr/bin/env python3
"""Preview / install the PGX_GVCF fix in the production tertiary pipeline.

Edits process PGX_GVCF in <tertiary-code>/modules/pgx_annotation.nf only:

  1. --max-mnp-distance 1 -> 0. With 1, GATK merges adjacent SNPs into an MNP
     and PharmCAT no longer finds the second position (CYP2C19, CYP2B6).
  2. A non-reference call whose GATK FILTER is neither PASS nor "." (LowQual)
     becomes 0/0, as the DRAGEN star allele caller does. Each rewritten call
     is printed to the task's stderr (.command.err).

This is the variant "m0_flt" that was compared with DRAGEN on 1,926 WGS
(docs/research/pgx/PGX_INHOUSE_VS_DRAGEN.md): 47 gene results fixed, 0 broken.

Default mode only PREVIEWS: the edited copy is written to --stage-dir and the
diff is printed. --install checks that the module did not change since the
preview, writes a timestamped backup next to it and prints the undo command.
Refuses to touch a module that does not look as expected.
"""
import argparse
import datetime
import difflib
import hashlib
import json
import os
import re
import shutil
import sys

MODULE = os.path.join("modules", "pgx_annotation.nf")
MARK = "FILTER 非 PASS"
VIEW = "    bcftools view ${sample_id}.raw.vcf.gz"
BGZIP = r"\n([ \t]*)\| bgzip -c > \$\{sample_id\}\.pharmcat\.vcf\.gz"
OLD_NOTE = "--max-mnp-distance 1 避免相鄰 SNP 合併成 MNP"
NEW_NOTE = "--max-mnp-distance 0 避免相鄰 SNP 合併成 MNP（設 1 仍會合併緊鄰的兩個 SNP）"

COMMENT = (
    "    # " + MARK + "（LowQual）的非 ref 呼叫改成 0/0，與 DRAGEN star allele caller 相同；\n"
    "    # 改寫的呼叫列在 .command.err（NGS-UI docs/ops/pgx_gvcf_filter）\n")
# Text of a Groovy triple-quoted string: \$ is a literal $ for awk; no backslash inside
# the regular expressions, so Groovy needs no further escaping.
FILTER = (
    "| awk 'BEGIN{FS=OFS=\"\\t\"} "
    "!/^#/ && \\$7!=\"PASS\" && \\$7!=\".\" "
    "{n=index(\\$10 \":\", \":\"); gt=substr(\\$10,1,n-1); "
    "if (gt ~ /[1-9]/) {"
    "print \"[PGX_GVCF] FILTER to 0/0:\",\\$1,\\$2,\\$4,\\$5,\\$7,\\$10 > \"/dev/stderr\"; "
    "gsub(/[0-9.]+/,\"0\",gt); \\$10=gt substr(\\$10,n)}} {print}' \\")


class PatchError(Exception):
    pass


def sha256(path):
    with open(path, "rb") as handle:
        return hashlib.sha256(handle.read()).hexdigest()


def read(path):
    with open(path, "r", encoding="utf-8", newline="") as handle:
        return handle.read()


def edit_module(text):
    """Return pgx_annotation.nf with only process PGX_GVCF changed."""
    if "\r\n" in text:
        raise PatchError("模組是 CRLF 換行，與預期不同")
    head = "process PGX_GVCF {"
    if text.count(head) != 1:
        raise PatchError("「%s」出現 %d 次（預期 1 次）" % (head, text.count(head)))
    start = text.index(head)
    after = re.compile(r"\n(?:process|workflow)\s+\w+").search(text, start + len(head))
    end = after.start() if after else len(text)
    before, block, rest = text[:start], text[start:end], text[end:]

    if MARK in block or re.search(r"--max-mnp-distance\s+0\b", block):
        raise PatchError("PGX_GVCF 已經改過（--max-mnp-distance 0 或 FILTER 過濾已存在）")
    block, count = re.subn(r"--max-mnp-distance\s+1(?=\s)", "--max-mnp-distance 0", block)
    if count != 1 or block.count("--max-mnp-distance") != 1:
        raise PatchError("PGX_GVCF 裡「--max-mnp-distance 1」不是剛好 1 次")
    if block.count(VIEW) != 1:
        raise PatchError("PGX_GVCF 裡「%s」不是剛好 1 次" % VIEW.strip())
    pipes = list(re.finditer(BGZIP, block))
    if len(pipes) != 1 or pipes[0].start() < block.index(VIEW):
        raise PatchError("PGX_GVCF 裡「| bgzip -c > ${sample_id}.pharmcat.vcf.gz」不是剛好 1 次")
    # The line before "| bgzip" must continue, or the new line would not be in the pipe.
    if not block[:pipes[0].start()].endswith("\\"):
        raise PatchError("「| bgzip」的前一行結尾不是反斜線，與預期不同")
    at = pipes[0].start()
    block = block[:at] + "\n" + pipes[0].group(1) + FILTER + block[at:]
    block = block.replace(VIEW, COMMENT + VIEW)
    if before.count(OLD_NOTE) == 1:
        before = before.replace(OLD_NOTE, NEW_NOTE)
    return before + block + rest


def die(message):
    print("ERROR: " + message, file=sys.stderr)
    return 1


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--tertiary-code", default="/home/pipeline/tertiary_code",
                        help="DGX: /datalake_Intermediate/pipeline/tertiary_code (default: %(default)s)")
    parser.add_argument("--stage-dir", default=os.path.expanduser("~/pgx_gvcf_filter_deploy"))
    parser.add_argument("--install", action="store_true")
    args = parser.parse_args(argv)

    module = os.path.join(os.path.abspath(args.tertiary_code), MODULE)
    if not os.path.isfile(module):
        return die("找不到 " + module)
    staged = os.path.join(args.stage_dir, os.path.basename(module))
    manifest = os.path.join(args.stage_dir, "manifest.json")

    if not args.install:
        old = read(module)
        try:
            new = edit_module(old)
        except PatchError as exc:
            return die("%s\n沒有修改任何檔案：%s" % (exc, module))
        os.makedirs(args.stage_dir, exist_ok=True)
        with open(staged, "w", encoding="utf-8", newline="") as handle:
            handle.write(new)
        with open(manifest, "w", encoding="utf-8") as handle:
            json.dump({"module": module, "sha256": sha256(module), "staged": sha256(staged)}, handle)
        print("=" * 72)
        print("只是預覽，正式檔案沒有修改。改好的副本：" + staged)
        print("=" * 72)
        sys.stdout.writelines(difflib.unified_diff(
            old.splitlines(keepends=True), new.splitlines(keepends=True),
            fromfile=module, tofile=module + " (new)", n=3))
        print("\n確認無誤後，加上 --install 再執行一次。")
        return 0

    if not (os.path.isfile(staged) and os.path.isfile(manifest)):
        return die("還沒有預覽；請先不加 --install 執行一次並看過 diff")
    with open(manifest, encoding="utf-8") as handle:
        recorded = json.load(handle)
    if (recorded.get("module") != module or recorded.get("sha256") != sha256(module)
            or recorded.get("staged") != sha256(staged)):
        return die("預覽之後檔案有變動，或預覽的是另一個檔案；請重新預覽")
    backup = "%s.bak-%s" % (module, datetime.datetime.now().strftime("%Y%m%d-%H%M%S"))
    shutil.copy2(module, backup)
    shutil.copyfile(staged, module)
    os.remove(manifest)
    print("已安裝：%s\n備份：%s" % (module, backup))
    print("\n要還原時執行：\n  cp -p %s %s" % (backup, module))
    return 0


if __name__ == "__main__":
    sys.exit(main())
