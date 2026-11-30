#!/usr/bin/env bash
# Install the monthly LitVar2 updater on the production NGS-UI host.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"

# Rendered for this host (paths from hosts/<host>.env); see install_ngs_ui_service.py.
python3 "$REPO_ROOT/scripts/install_ngs_ui_service.py" --no-web --timer litvar2-update --install
sudo systemctl enable --now ngs-ui-litvar2-update.timer
systemctl status --no-pager ngs-ui-litvar2-update.timer
