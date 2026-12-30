#!/usr/bin/env bash
set -euo pipefail
dir="$(cd -- "$(dirname -- "$0")" && pwd)"
"${VLE_PYTHON:-python3}" "$dir/navigate.py" "${VLE_WORKSPACE_DIR:-/workspace}"
