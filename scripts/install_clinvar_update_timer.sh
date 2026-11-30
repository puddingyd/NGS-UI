#!/usr/bin/env bash
# Install the weekly ClinVar updater on the production NGS-UI host.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"

# Rendered for this host (paths from hosts/<host>.env); see install_ngs_ui_service.py.
python3 "$REPO_ROOT/scripts/install_ngs_ui_service.py" --no-web --timer clinvar-update --install
sudo systemctl enable --now ngs-ui-clinvar-update.timer
sudo systemctl start --no-block ngs-ui-clinvar-update.service
systemctl status --no-pager ngs-ui-clinvar-update.timer
