import os

# Tests never start the detached 待分析清單 refresh (services/analysis_queue.py).
os.environ.setdefault("NGS_UI_ANALYSIS_QUEUE_AUTO", "0")

# Tests never read or write the real manual 院內常見 lists (services/inhouse_common_lists.py).
import tempfile as _tempfile

os.environ.setdefault("NGS_UI_INHOUSE_COMMON_LISTS",
                      os.path.join(_tempfile.mkdtemp(prefix="ngs-ui-test-lists-"), "inhouse_common_lists.json"))
