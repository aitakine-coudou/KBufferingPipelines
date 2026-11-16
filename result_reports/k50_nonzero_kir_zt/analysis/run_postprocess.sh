#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
for NAME in gK0 gK5; do
 cd "$ROOT/$NAME"
 for script in analyse_profiles.py additional_analyses.py waveform_and_sham.py export_handoff.py summarize_new.py; do
  echo "=== $NAME/$script ==="
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python "analysis/$script"
 done
done
