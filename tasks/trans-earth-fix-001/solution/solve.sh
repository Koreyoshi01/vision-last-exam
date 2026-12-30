#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
dir="$(cd -- "$(dirname -- "$0")" && pwd)"
"${VLE_PYTHON:-python3}" "$dir/navigate.py" "${VLE_WORKSPACE_DIR:-/workspace}"
