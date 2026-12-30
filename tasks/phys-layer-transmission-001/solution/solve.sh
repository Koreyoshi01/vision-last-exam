#!/usr/bin/env bash
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
work="${VLE_WORKSPACE_DIR:-/workspace}"
record="$(mktemp)"
trap 'rm -f "$record"' EXIT
"${VLE_PYTHON:-python3}" -B "$here/bus/read_braid.py" "$work" "$record"
"${VLE_PYTHON:-python3}" -B "$here/read.py" "$work" "$record"
