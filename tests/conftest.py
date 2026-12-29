import os

# Tests never start the detached 待分析清單 refresh (services/analysis_queue.py).
os.environ.setdefault("NGS_UI_ANALYSIS_QUEUE_AUTO", "0")

# Tests never read or write the real manual 院內常見 lists (services/inhouse_common_lists.py).
import tempfile as _tempfile

os.environ.setdefault("NGS_UI_INHOUSE_COMMON_LISTS",
                      os.path.join(_tempfile.mkdtemp(prefix="ngs-ui-test-lists-"), "inhouse_common_lists.json"))


import pytest as _pytest


@_pytest.fixture
def vcep_on(monkeypatch):
    """Rulebook with the ClinGen gene-specific criteria used (off by default since v1.24)."""
    from app.services.acmg_engine import engine, validation
    book = validation.merge_rulebook(engine.load_rulebook(), validation.RULE_VARIANTS["vcep_on"])
    monkeypatch.setattr(engine, "load_rulebook", lambda path=None: book)
    return book
