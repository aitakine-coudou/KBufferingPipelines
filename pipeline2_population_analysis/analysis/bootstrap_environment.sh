#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"
PYTHON_BIN=${PYTHON_BIN:-python3}
"$PYTHON_BIN" -m venv .venv
# shellcheck disable=SC1091
source .venv/bin/activate
python -m pip install --upgrade pip setuptools wheel
python -m pip install -r requirements.txt
python -m compileall -q src
./bin/kbuffer --help >/dev/null
echo "Environment ready. Activate with: source '$ROOT/.venv/bin/activate'"
echo "Run the pipeline with: '$ROOT/bin/kbuffer'"
