"""UI-created custom panels live in NGS_UI_HOME/custom_panels, not in the repo."""
import importlib.util
import subprocess
from collections import defaultdict
from pathlib import Path

import pytest

from app.services import phenotype_scorer as ps

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def panel_dirs(tmp_path, monkeypatch):
    shipped, user = tmp_path / "repo_custom", tmp_path / "home_custom"
    shipped.mkdir()
    (shipped / "Shipped.txt").write_text("#source: lab\nBRCA1\n")
    (shipped / "panel_metadata.tsv").write_text("panel_name\tsource\toutput_name\nShipped\tlab\tShipped panel\n")
    monkeypatch.setattr(ps, "PANELS_DIR", tmp_path / "none")
    monkeypatch.setattr(ps, "CUSTOM_PANELS_DIR", shipped)
    monkeypatch.setattr(ps, "CUSTOM_PANEL_METADATA_PATH", shipped / "panel_metadata.tsv")
    monkeypatch.setattr(ps, "USER_PANELS_DIR", user)
    monkeypatch.setattr(ps, "USER_PANEL_METADATA_PATH", user / "panel_metadata.tsv")
    monkeypatch.setattr(ps, "_LOADED", True)
    monkeypatch.setattr(ps, "_PANEL_TO_GENES", {})
    monkeypatch.setattr(ps, "_HPO_TO_GENES", defaultdict(set))
    monkeypatch.setattr(ps, "_PANEL_META", {})
    monkeypatch.setattr(ps, "_canonical_gene", lambda g: g.strip())
    return shipped, user


def test_new_panel_goes_to_ngs_ui_home_and_both_dirs_are_read(panel_dirs):
    shipped, user = panel_dirs
    result = ps.register_custom_panel("My panel", ["TP53", "TP53", "PTEN"], source="ward")
    assert result["name"] == "My_panel"
    assert (user / "My_panel.txt").read_text() == "#source: ward\nTP53\nPTEN\n"
    assert (user / "panel_metadata.tsv").read_text() == (
        "panel_name\tsource\toutput_name\nMy_panel\tward\tMy_panel\n")
    assert sorted(p.name for p in shipped.iterdir()) == ["Shipped.txt", "panel_metadata.tsv"]
    panels = ps._load_panels()
    assert panels == {"Shipped": {"BRCA1"}, "My_panel": {"TP53", "PTEN"}}
    assert ps._PANEL_META["Shipped"]["output_name"] == "Shipped panel"
    assert ps._PANEL_META["My_panel"]["source"] == "ward"
    with pytest.raises(ValueError):
        ps.register_custom_panel("My_panel", ["X"])


def test_signature_sees_a_panel_added_by_another_host(panel_dirs, tmp_path):
    _, user = panel_dirs
    table = type("T", (), {"table_id": "t", "gene_table": tmp_path / "missing.tsv"})()
    before = ps._table_signature(table)
    user.mkdir()
    (user / "Other.txt").write_text("GENE\n")
    assert ps._table_signature(table) != before


def load_mover():
    spec = importlib.util.spec_from_file_location("move_user_custom_panels",
                                                  ROOT / "scripts" / "move_user_custom_panels.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def git(repo, *args):
    subprocess.run(["git", "-C", str(repo), *args], check=True, capture_output=True)


def test_move_script_moves_untracked_panels_and_restores_metadata(tmp_path):
    repo = tmp_path / "NGS-UI"
    panels = repo / "phenotype_data" / "custom_panels"
    panels.mkdir(parents=True)
    (panels / "Shipped.txt").write_text("BRCA1\n")
    committed = "panel_name\tsource\toutput_name\nShipped\tlab\tShipped\n"
    (panels / "panel_metadata.tsv").write_text(committed)
    git(repo, "init", "-q")
    git(repo, "add", ".")
    git(repo, "-c", "user.email=t@t", "-c", "user.name=t", "commit", "-qm", "init")
    (panels / "Ward_A.txt").write_text("#source: ward\nTP53\n")
    (panels / "panel_metadata.tsv").write_text(
        "panel_name\tsource\toutput_name\nShipped\tlab\tShipped (edited)\nWard_A\tward\tWard_A\n")
    dest = tmp_path / "home" / "custom_panels"
    mover = load_mover()
    p = mover.plan(repo, dest)
    assert [f.name for f in p["files"]] == ["Ward_A.txt"]
    assert [r["panel_name"] for r in p["rows"]] == ["Ward_A"]
    assert [edited["output_name"] for _, edited in p["changed"]] == ["Shipped (edited)"]
    mover.apply(repo, dest, p)
    assert (dest / "Ward_A.txt").read_text() == "#source: ward\nTP53\n"
    assert (dest / "panel_metadata.tsv").read_text() == (
        "panel_name\tsource\toutput_name\nWard_A\tward\tWard_A\nShipped\tlab\tShipped (edited)\n")
    assert not (panels / "Ward_A.txt").exists()
    assert (panels / "panel_metadata.tsv").read_text() == committed
    again = mover.plan(repo, dest)
    assert not again["files"] and not again["rows"] and not again["changed"]
    # The edited name still wins once both metadata files are loaded.
    meta = ps._load_custom_panel_metadata(panels / "panel_metadata.tsv")
    meta.update(ps._load_custom_panel_metadata(dest / "panel_metadata.tsv"))
    assert meta["Shipped"]["output_name"] == "Shipped (edited)"
