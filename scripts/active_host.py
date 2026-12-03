#!/usr/bin/env python3
"""Which host serves NGS-UI (data/active_host.json); see services/active_host.py.

  python3 scripts/active_host.py            # show the record
  python3 scripts/active_host.py release --force
      # mark the record released, e.g. the serving host is down and its
      # heartbeat is not yet two minutes old.  Only use this when that
      # host's ngs-ui is really stopped; then restart ngs-ui here.

Reads NGS_UI_HOME like the service (run it from the repo on the shared home).
"""
import argparse
import datetime
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "backend"))

from app.services import active_host  # noqa: E402


def _when(value):
    if not value:
        return "—"
    stamp = datetime.datetime.fromtimestamp(float(value)).strftime("%Y-%m-%d %H:%M:%S")
    return f"{stamp}（{int(time.time() - float(value))} 秒前）"


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="action")
    rel = sub.add_parser("release")
    rel.add_argument("--force", action="store_true", required=True)
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args(argv)
    if args.action == "release":
        record = active_host.release(force=True)
        print(f"released: {record.get('host') or '（沒有紀錄）'}")
        return 0
    record = active_host.read()
    if args.json:
        print(json.dumps({"file": str(active_host.path()), "record": record,
                          "serving": active_host.serving(record)}, ensure_ascii=False, indent=1))
        return 0
    print(f"設定檔：{active_host.path()}")
    if not record:
        print("沒有紀錄（還沒有主機啟動過，或檔案已刪除）")
        return 0
    state = "服務中" if active_host.serving(record) else ("已正常停止" if record.get("released_at") else "心跳已停（主機或服務可能已停）")
    print(f"主機：{record.get('host')}（{record.get('machine', '')}）  狀態：{state}")
    print(f"啟動：{_when(record.get('started_at'))}")
    print(f"心跳：{_when(record.get('heartbeat'))}")
    if record.get("released_at"):
        print(f"停止：{_when(record.get('released_at'))}")
    if record.get("previous_host"):
        print(f"前一台：{record['previous_host']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
