#!/usr/bin/env bash
# Read-only: print the software versions an NGS-UI host actually runs, for
# building a container image (e.g. B200) or comparing DGM and DGX.
# Writes nothing; safe while the service runs.
#
#   bash scripts/runtime_inventory.sh                # this host, env from hosts/<host>.env
#   bash scripts/runtime_inventory.sh --env FILE     # use another host env file
#
# Output: plain text sections; the pip freeze section is the exact package
# list to pin in a Dockerfile.

set -u
ENV_FILE=""
while [ $# -gt 0 ]; do
    case "$1" in
        --env) ENV_FILE="$2"; shift 2 ;;
        -h|--help) sed -n '2,10p' "$0"; exit 0 ;;
        *) echo "unknown option: $1" >&2; exit 2 ;;
    esac
done

REPO="$(cd "$(dirname "$0")/.." && pwd)"
HOME_DIR="${NGS_UI_HOME:-$(dirname "$REPO")}"

# Host env file: --env, else the one the installed unit reads, else none.
if [ -z "$ENV_FILE" ] && command -v systemctl >/dev/null 2>&1; then
    ENV_FILE="$(systemctl show -p EnvironmentFiles --value ngs-ui 2>/dev/null | cut -d' ' -f1)"
fi
VENV_PY=""
HOST_PATH=""
if [ -n "$ENV_FILE" ] && [ -r "$ENV_FILE" ]; then
    # Only these two keys; the file also holds secrets we never print.
    VENV_PY="$(grep -E '^NGS_UI_VENV_PYTHON=' "$ENV_FILE" | tail -1 | cut -d= -f2-)"
    HOST_PATH="$(grep -E '^PATH=' "$ENV_FILE" | tail -1 | cut -d= -f2-)"
fi
[ -n "$HOST_PATH" ] && export PATH="$HOST_PATH:$PATH"

section() { printf '\n===== %s =====\n' "$1"; }
ver() {   # ver LABEL CMD... : first line of the command's output, or MISSING
    local label="$1"; shift
    if command -v "$1" >/dev/null 2>&1; then
        local out
        out="$("$@" 2>&1 | grep -avE '^\s*$|^Picked up ' | head -1)"
        printf '%-14s %-45s %s\n' "$label" "$out" "$(command -v "$1")"
    else
        printf '%-14s MISSING\n' "$label"
    fi
}

section "host"
echo "hostname   $(hostname)"
echo "repo       $REPO ($(git -C "$REPO" rev-parse --short HEAD 2>/dev/null || echo '?'))"
echo "home       $HOME_DIR"
echo "env file   ${ENV_FILE:-none}"
[ -r /etc/os-release ] && . /etc/os-release && echo "os         ${PRETTY_NAME:-?}"
echo "kernel     $(uname -r)"
echo "glibc      $(ldd --version 2>&1 | head -1)"
echo "user       $(id)"
echo "umask      $(umask)"

section "python (platform venv)"
PY="${VENV_PY:-${NGS_UI_VENV_PYTHON:-}}"
[ -z "$PY" ] && [ -x "$REPO/.venv/bin/python" ] && PY="$REPO/.venv/bin/python"
if [ -n "$PY" ] && [ -x "$PY" ]; then
    echo "python     $("$PY" -c 'import sys;print(sys.version.split()[0], sys.executable)')"
    echo "sqlite     $("$PY" -c 'import sqlite3;print(sqlite3.sqlite_version)')"
    echo "base       $("$PY" -c 'import sys;print(sys.base_prefix)')"
    section "pip freeze"
    "$PY" -m pip freeze 2>/dev/null
else
    echo "venv python not found (set NGS_UI_VENV_PYTHON in the host env file or pass --env)"
fi

section "system tools"
ver bash        bash --version
ver git         git --version
ver tmux        tmux -V
ver ssh         ssh -V
ver rsync       rsync --version
ver curl        curl --version
ver wget        wget --version
ver gzip        gzip --version
ver pigz        pigz --version
ver awk         awk --version
ver gawk        gawk --version
ver flock       flock --version
ver sqlite3     sqlite3 --version
ver node        node --version

section "bio / pipeline tools on PATH"
ver bcftools    bcftools --version
ver samtools    samtools --version
ver tabix       tabix --version
ver bgzip       bgzip --version
ver java        java -version
ver nextflow    nextflow -version
ver apptainer   apptainer --version
ver singularity singularity --version
ver redis       redis-server --version
ver nvidia-smi  nvidia-smi --query-gpu=name,driver_version --format=csv,noheader

section "nextflow details"
if command -v nextflow >/dev/null 2>&1; then
    nextflow -version 2>&1 | grep -iE 'version|build' | head -3
    echo "NXF_HOME=${NXF_HOME:-$HOME/.nextflow}"
    ls -1 "${NXF_HOME:-$HOME/.nextflow}/assets" 2>/dev/null | sed 's/^/  asset: /'
fi

section "container images"
for dir in "$HOME_DIR/containers" \
           "${NGS_UI_BIOTOOLS_DIR:-/home/pipeline/reference/hg38/ngs_ui}/containers" \
           /datalake_Intermediate/pipeline/nextflow_containers \
           /home/pipeline/nextflow_containers; do
    [ -d "$dir" ] || continue
    echo "[$dir]"
    find "$dir" -maxdepth 1 \( -name '*.sif' -o -name '*.img' \) -printf '  %-60f %8kK  %TY-%Tm-%Td\n' 2>/dev/null | sort
done

section "java tools (Exomiser / LIRICAL / PharmCAT)"
for d in "${NGS_UI_BIOTOOLS_DIR:-/home/pipeline/reference/hg38/ngs_ui}" "$HOME_DIR/biotools"; do
    [ -d "$d" ] || continue
    find "$d" -maxdepth 2 -name '*.jar' -printf '  %p  %kK\n' 2>/dev/null | sort
done

section "services"
if command -v systemctl >/dev/null 2>&1; then
    for u in ngs-ui ngs-ui-worker ngs-ui-redis redis-server redis; do
        systemctl cat "$u" >/dev/null 2>&1 || continue
        echo "  $u: $(systemctl is-active "$u" 2>/dev/null)"
    done
    echo "  linger: $(loginctl show-user "$(id -un)" -p Linger --value 2>/dev/null || echo '?')"
fi
echo "  user crontab: $(crontab -l >/dev/null 2>&1 && echo yes || echo 'none or not allowed')"
