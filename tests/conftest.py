import os

# Tests never start the detached 待分析清單 refresh (services/analysis_queue.py).
os.environ.setdefault("NGS_UI_ANALYSIS_QUEUE_AUTO", "0")
