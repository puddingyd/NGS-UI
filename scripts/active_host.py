#!/usr/bin/env python3
"""Which hosts serve NGS-UI (data/active_host.json); see services/active_host.py.

  python3 scripts/active_host.py            # every host: state, heartbeat, version
  python3 scripts/active_host.py release --force --host dgm
      # mark that host stopped, e.g. its machine is down and the heartbeat is
      # not yet two minutes old.  Only use this when that host's ngs-ui is
      # really stopped (needed only in exclusive mode or for a renamed host).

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
    rel.add_argument("--host", required=True, help="host name to mark stopped (dgm, dgx ...)")
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args(argv)
    if args.action == "release":
        entry = active_host.release(host=args.host, force=True)
        print(f"released: {args.host}" if entry else f"沒有 {args.host} 的紀錄")
        return 0
    rows = active_host.hosts_view()
    if args.json:
        print(json.dumps({"file": str(active_host.path()), "mode": active_host.mode(),
                          "hosts": rows, "warnings": active_host.warnings(rows)},
                         ensure_ascii=False, indent=1))
        return 0
    print(f"設定檔：{active_host.path()}")
    print(f"模式：{active_host.mode()}（這個指令所在環境的 NGS_UI_ACTIVE_HOST_MODE；服務的設定在 hosts/*.env）")
    print(f"目前 repo 版本：{active_host.code_version() or '?'}")
    if not rows:
        print("沒有紀錄（還沒有主機啟動過，或檔案已刪除）")
        return 0
    for row in rows:
        state = "服務中" if row["serving"] else ("已正常停止" if row["released"] else "心跳已停（主機或服務可能已停）")
        machine = f"（{row['machine']}）" if row["machine"] else ""
        print(f"\n主機：{row['host']}{machine}  狀態：{state}  版本：{row['version'] or '?'}")
        print(f"  啟動：{_when(row['started_at'])}")
        print(f"  心跳：{_when(row['heartbeat'])}")
    for warning in active_host.warnings(rows):
        print(f"\n注意：{warning}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
