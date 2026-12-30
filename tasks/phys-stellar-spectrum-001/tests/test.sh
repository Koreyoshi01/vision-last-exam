#!/usr/bin/env bash
set -euo pipefail
dir="$(cd -- "$(dirname -- "$0")" && pwd)"
logs="${VLE_LOG_DIR:-/logs/verifier}"
mkdir -p "$logs"
"${VLE_PYTHON:-python3}" "$dir/evaluate.py" "${VLE_WORKSPACE_DIR:-/workspace}/answer.json" "$logs"
test -s "$logs/reward.txt"
cat "$logs/report.json"
