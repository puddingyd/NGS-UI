#!/usr/bin/env bash
# Start NGS-UI inside the runtime image: Redis + RQ worker in the background,
# the web service in the foreground. Same commands as the systemd units in
# deploy/systemd/. Code is read from $NGS_UI_HOME/NGS-UI (bind-mounted).
#
# Optional env:
#   NGS_UI_HOME        default /datalake_Intermediate/pipeline/NGS_UI
#   NGS_UI_HOST        default b200; reads $NGS_UI_HOME/hosts/$NGS_UI_HOST.env
#   NGS_UI_REPO        default $NGS_UI_HOME/NGS-UI
#   NGS_UI_PORT        default 8765
#   NGS_UI_REDIS_DIR   default $NGS_UI_HOME/hosts/$NGS_UI_HOST-redis
#   NGS_UI_START_REDIS 0 = use an existing Redis at REDIS_URL
#   NGS_UI_START_WORKER 0 = do not start the RQ worker
set -euo pipefail
umask 0002

: "${NGS_UI_HOME:=/datalake_Intermediate/pipeline/NGS_UI}"
: "${NGS_UI_HOST:=b200}"
IMAGE_PATH="$PATH"
IMAGE_PY=/opt/ngs_ui/venv/bin/python

ENV_FILE="$NGS_UI_HOME/hosts/$NGS_UI_HOST.env"
if [ -r "$ENV_FILE" ]; then
    set -a; . "$ENV_FILE"; set +a
    echo "[entrypoint] env file $ENV_FILE"
else
    echo "[entrypoint] no env file $ENV_FILE; using defaults"
fi
# The image's tools come first; the env file may name host-only paths.
export PATH="$IMAGE_PATH${PATH:+:$PATH}"
export NGS_UI_HOME NGS_UI_HOST
export NGS_UI_VENV_PYTHON="$IMAGE_PY"
: "${NGS_UI_REPO:=$NGS_UI_HOME/NGS-UI}"
: "${NGS_UI_PORT:=8765}"
: "${NGS_UI_REDIS_DIR:=$NGS_UI_HOME/hosts/$NGS_UI_HOST-redis}"
export PYTHONPATH="$NGS_UI_REPO/backend"

if [ ! -d "$NGS_UI_REPO/backend/app" ]; then
    echo "[entrypoint] repo not found: $NGS_UI_REPO (mount NGS_UI_HOME)" >&2
    exit 1
fi
# Nextflow and other tools write under $HOME; the run user may have none.
if [ -z "${HOME:-}" ] || [ ! -w "${HOME}" ]; then
    export HOME="/tmp/ngs-ui-home-$(id -u)"
    mkdir -p "$HOME"
fi
cd "$NGS_UI_REPO"

if [ "${NGS_UI_START_REDIS:-1}" != "0" ]; then
    mkdir -p "$NGS_UI_REDIS_DIR"
    redis-server --bind 127.0.0.1 --port 6379 --protected-mode yes \
        --dir "$NGS_UI_REDIS_DIR" --save 60 1 --appendonly no &
    echo "[entrypoint] redis pid $!"
fi
if [ "${NGS_UI_START_WORKER:-1}" != "0" ]; then
    ( sleep 2; exec rq worker --url "${REDIS_URL:-redis://127.0.0.1:6379/0}" ngs-ui ) &
    echo "[entrypoint] rq worker pid $!"
fi

echo "[entrypoint] web on :$NGS_UI_PORT (host $NGS_UI_HOST, home $NGS_UI_HOME)"
exec "$IMAGE_PY" -m uvicorn app.main:app --host 0.0.0.0 --port "$NGS_UI_PORT"
