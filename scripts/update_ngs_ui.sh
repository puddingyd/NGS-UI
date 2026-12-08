#!/usr/bin/env bash
# Update NGS-UI and restart it on DGM and DGX (run on DGM).
#
#   update-ngs-ui            git pull; restart only when there are new commits
#   update-ngs-ui --restart  restart even without new commits
#
# DGM and DGX share the repo on the datalake, so one git pull updates both;
# each host then restarts its own ngs-ui and ngs-ui-worker.  sudo asks for the
# password on DGM and again on DGX (ssh -t).  Overrides: NGS_UI_REPO,
# NGS_UI_DGX_SSH (user@host), NGS_UI_DGX_SSH_KEY, NGS_UI_PORT.
#
# Everything is inside main() so bash has read the whole script before
# git pull replaces this file.
main() {
  set -euo pipefail
  local repo="${NGS_UI_REPO:-/datalake_Intermediate/pipeline/NGS_UI/NGS-UI}"
  local dgx="${NGS_UI_DGX_SSH:-n102968@10.11.33.75}"
  local key="${NGS_UI_DGX_SSH_KEY:-$HOME/.ssh/ngs_ui_dgx_ed25519}"
  local port="${NGS_UI_PORT:-8765}"
  local services="ngs-ui ngs-ui-worker"
  local force=0
  [ "${1:-}" = "--restart" ] && force=1

  cd "$repo"
  local before after
  before=$(git rev-parse HEAD)
  echo "== git pull ($repo)"
  git pull --ff-only
  after=$(git rev-parse HEAD)
  if [ "$before" = "$after" ]; then
    echo "沒有新的 commit（$(git log -1 --format='%h %s')）"
    if [ "$force" = 0 ]; then
      echo "不重啟；要重啟請加 --restart"
      return 0
    fi
  else
    git log --oneline "$before..$after"
  fi

  echo "== DGM：重啟 $services"
  sudo systemctl restart $services
  systemctl is-active $services

  echo "== DGX（$dgx）：重啟 $services"
  ssh -t -i "$key" -o IdentitiesOnly=yes -o ConnectTimeout=10 "$dgx" \
    "echo \"DGX 程式版本：\$(git -C '$repo' log -1 --format='%h %s')\"; sudo systemctl restart $services && systemctl is-active $services"

  echo "== 等待服務回應（啟動需要幾秒到幾十秒）"
  local host ok n
  for host in dgm dgx; do
    ok=0
    for n in $(seq 1 30); do
      if [ "$host" = dgm ]; then
        curl -fs -o /dev/null "http://127.0.0.1:$port/api/healthz" && ok=1
      else
        ssh -i "$key" -o IdentitiesOnly=yes -o ConnectTimeout=10 "$dgx" \
          "curl -fs -o /dev/null http://127.0.0.1:$port/api/healthz" && ok=1
      fi
      [ "$ok" = 1 ] && break
      sleep 2
    done
    if [ "$ok" = 1 ]; then echo "$host：服務正常（約 $(( (n - 1) * 2 )) 秒）"; else echo "$host：60 秒內沒有回應，請檢查 journalctl -u ngs-ui"; fi
  done
}
main "$@"
exit
