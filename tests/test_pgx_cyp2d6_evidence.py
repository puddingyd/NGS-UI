import importlib.util
from pathlib import Path

spec = importlib.util.spec_from_file_location(
    "cyp2d6_evidence", Path(__file__).resolve().parents[1] / "scripts/pgx_compare/cyp2d6_evidence.py")
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)


def test_count_bases_skips_read_starts_and_indels():
    # ^] read start + mapq char, +2AC insertion, -1T deletion, $ read end
    assert mod.count_bases("^]CcTt+2ACg-1Ta$*") == {"A": 1, "C": 2, "G": 1, "T": 2}


def test_mean_median():
    assert mod.mean_median([]) == (0.0, 0.0)
    assert mod.mean_median([10, 20, 60]) == (30.0, 20.0)


def test_default_sets_are_distinct():
    assert len(mod.DIFF_45) == 45 and len(set(mod.DIFF_45)) == 45
    assert not set(mod.CONTROLS) & set(mod.DIFF_45)
