#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "$0")" && pwd)"
python -m compileall -q "$ROOT/scripts" "$ROOT/engine" "$ROOT/tests"
python -m unittest discover -s "$ROOT/tests" -v
bash -n "$ROOT/run_clarified_full_dataset.sh"
echo "PASS: clarified V2 static and unit tests"
