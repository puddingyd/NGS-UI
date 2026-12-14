"""Order same-batch comparison samples for the IGV modal.

The IGV modal shows the case's BAM plus two samples from the same run or
batch. They used to be the first two alphabetically; now the samples whose
number is closest to the case come first (e.g. 26G00203 → 26G00202,
26G00204), since those were usually sequenced together. For events on
chrX/chrY, samples of the same sex come first (then unknown, then the
other sex), so a normal male does not look like a chrX loss next to a
female case.
"""
from __future__ import annotations

import json
import re

from . import ploidy, prioritization, sample_layout

_NUMBER_RE = re.compile(r"^(\d{2}[A-Za-z]+)(\d+)")
# Sex is only read for this many closest samples (one small file each).
SEX_LOOKUP_LIMIT = 16


def sample_number(sid: str) -> tuple[str, int] | None:
    """``26G00203`` → (``26G``, 203); suffixes such as ``R`` or ``_2`` are ignored."""
    m = _NUMBER_RE.match(str(sid or "").strip())
    if not m:
        return None
    return m.group(1).upper(), int(m.group(2))


def is_sex_chrom(chrom: str) -> bool:
    c = str(chrom or "").strip().upper()
    if c.startswith("CHR"):
        c = c[3:]
    return c in {"X", "Y"}


def sample_sex(sid: str, source: str = "") -> str:
    """'XY' / 'XX' from the copied ploidy VCF, else the registered sex; '' unknown."""
    suffixes = ["-dragen"] if source == "dragen" else ["-nckuh", "-inhouse"] if source == "inhouse" else []
    for ui_id in [f"{sid}{s}" for s in suffixes] + [sid]:
        karyotype = reported = ""
        try:
            karyotype = ploidy.load_sample_ploidy(ui_id).get("karyotype") or ""
        except Exception:
            pass
        try:
            path = sample_layout.state_file(ui_id, "sample_metadata.json")
            if path.is_file():
                meta = json.loads(path.read_text(encoding="utf-8"))
                reported = meta.get("sex") or meta.get("Sex") or ""
        except Exception:
            pass
        sex = prioritization.norm_sex(karyotype, reported)
        if sex:
            return sex
    return ""


def _number_key(primary: tuple[str, int] | None, sid: str):
    num = sample_number(sid)
    if primary and num and num[0] == primary[0]:
        return (0, abs(num[1] - primary[1]), num[1] > primary[1], sid)
    return (1, 0, False, sid)


def rank(primary_sid: str, candidates: list[dict], *, chrom: str = "",
         source: str = "") -> list[dict]:
    """Return ``candidates`` (dicts with ``sample_id``) closest first.

    Ties in distance put the lower number first. For chrX/chrY the closest
    :data:`SEX_LOOKUP_LIMIT` get a ``sex`` field and are reordered same sex
    → unknown → other sex (number distance within each group).
    """
    primary = sample_number(primary_sid)
    ordered = sorted(candidates, key=lambda c: _number_key(primary, c.get("sample_id", "")))
    if not is_sex_chrom(chrom):
        return ordered
    own = sample_sex(primary_sid, source)
    head = ordered[:SEX_LOOKUP_LIMIT]
    for c in head:
        c["sex"] = sample_sex(c.get("sample_id", ""), c.get("source", source))
    if not own:
        return ordered

    def sex_rank(c: dict) -> int:
        sex = c.get("sex", "")
        return 0 if sex == own else 1 if not sex else 2

    head = sorted(head, key=sex_rank)  # stable: keeps number order per group
    return head + ordered[SEX_LOOKUP_LIMIT:]
