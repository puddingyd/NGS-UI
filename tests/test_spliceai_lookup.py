"""Direct SpliceAI lookup (replaces the VEP plugin that dropped renamed genes)."""
import sys
import textwrap
from pathlib import Path

from app.services import spliceai_lookup as SL

FAKE_TABIX = textwrap.dedent('''\
    #!PYTHON
    import sys
    args = sys.argv[1:]
    if args[0] == "-l":
        names = []
        for line in open(args[1]):
            if not line.startswith("#") and line.split("\\t")[0] not in names:
                names.append(line.split("\\t")[0])
        print("\\n".join(names))
        sys.exit(0)
    regions = {tuple(l.split("\\t")[:2]) for l in open(args[1]).read().splitlines() if l}
    for line in open(args[2]):
        if not line.startswith("#") and tuple(line.split("\\t")[:2]) in regions:
            sys.stdout.write(line)
''').replace("#!PYTHON", "#!" + sys.executable)


def _setup(tmp_path):
    tabix = tmp_path / "tabix"
    tabix.write_text(FAKE_TABIX)
    tabix.chmod(0o755)
    snv = tmp_path / "snv.vcf.gz"
    snv.write_text(
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "6\t26204665\t.\tC\tA\t.\t.\tSpliceAI=A|HIST1H4E|0.00|0.00|0.00|0.00|2|-1|1|-32\n"
        "6\t26204665\t.\tC\tT\t.\t.\tSpliceAI=T|HIST1H4E|0.00|0.00|0.02|0.00|-2|-1|-32|13\n"
        "7\t100\t.\tG\tA\t.\t.\tSpliceAI=A|GENEA|0.10|0.00|0.00|0.00|1|1|1|1,A|GENEB|0.00|0.80|0.00|0.00|1|1|1|1\n")
    indel = tmp_path / "indel.vcf.gz"
    indel.write_text("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                     "6\t26204700\t.\tCA\tC\t.\t.\tSpliceAI=C|HIST1H4E|0.30|0.00|0.00|0.00|1|1|1|1\n")
    return tabix, snv, indel


def test_parse_info_and_choose():
    entries = SL.parse_info("X=1;SpliceAI=T|A|0.01|-0.50|0.2|0|1|1|1|1,T|B|0.9|0|0|0|1|1|1|1")
    assert entries == [("T", "A", 0.5), ("T", "B", 0.9)]
    pairs = [(s, v) for _a, s, v in entries]
    assert SL.choose(pairs, {"A"}) == 0.5          # the variant's own gene
    assert SL.choose(pairs, {"OTHER"}) == 0.9      # no gene matches: max over all
    assert SL.choose([], {"A"}) is None


def test_lookup_matches_previous_symbols_chr_prefix_and_indels(tmp_path):
    tabix, snv, indel = _setup(tmp_path)
    sites = {("chr6", "26204665", "C", "T"): {"H4C5", "H2BC7"},     # HIST1H4E is H4C5's previous symbol
             ("chr6", "26204700", "CA", "C"): {"H4C5"},
             ("chr7", "100", "G", "A"): {"GENEA"},
             ("chr7", "100", "G", "C"): {"GENEA"},                  # not in the file
             ("chr9", "5", "A", "G"): set()}                         # contig not in the file
    out = SL.lookup(sites, snv=snv, indel=indel, tabix=str(tabix))
    assert out == {("chr6", "26204665", "C", "T"): 0.02,
                   ("chr6", "26204700", "CA", "C"): 0.3,
                   ("chr7", "100", "G", "A"): 0.1}


def test_runner_fill_spliceai_only_fills_missing(tmp_path, monkeypatch):
    from app.services.acmg_engine import runner
    tabix, snv, indel = _setup(tmp_path)
    monkeypatch.setattr(SL, "default_paths", lambda: (snv, indel))
    monkeypatch.setattr(SL, "tabix_binary", lambda: str(tabix))
    for p in (snv, indel):
        Path(f"{p}.tbi").write_text("")
    groups = {"chr6-26204665-C-T": [
        {"CHROM": "chr6", "POS": "26204665", "REF": "C", "ALT": "T", "GENE": "H4C5", "SPLICEAI_MAX": ""},
        {"CHROM": "chr6", "POS": "26204665", "REF": "C", "ALT": "T", "GENE": "H2BC7", "SPLICEAI_MAX": "0.5"}]}
    assert runner.fill_spliceai(groups) == 1
    rows = groups["chr6-26204665-C-T"]
    assert rows[0]["SPLICEAI_MAX"] == "0.0200" and rows[1]["SPLICEAI_MAX"] == "0.5"
