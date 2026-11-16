#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DATA_ROOT=${1:?Usage: ./run_full_dataset.sh '/absolute/path/Kabeer full Data' [run_dir]}
RUN_DIR=${2:-"$ROOT/runs/full_dataset"}
KBUFFER="$ROOT/bin/kbuffer"

"$KBUFFER" doctor --data-root "$DATA_ROOT"
"$KBUFFER" scan --data-root "$DATA_ROOT" --output "$RUN_DIR/00_preflight"

echo "Review: $RUN_DIR/00_preflight/cohort_manifest.csv"
echo "Review: $RUN_DIR/00_preflight/preflight_issues.csv"
echo "Review: $RUN_DIR/00_preflight/notebook_qc_flags.csv"
echo "Resolve any AMBIGUOUS_MULTIPLE_PXP entries by setting PXPOverride, then run:"
echo "\"$KBUFFER\" extract --data-root \"$DATA_ROOT\" --manifest \"$RUN_DIR/00_preflight/cohort_manifest.csv\" --timing \"$ROOT/config/timing_overrides.csv\" --qc \"$ROOT/config/manual_qc.csv\" --output \"$RUN_DIR/01_extracted\""
echo "\"$KBUFFER\" analyze --input \"$RUN_DIR/01_extracted\" --output \"$RUN_DIR/02_analysis\" --bootstrap 20000 --seed 20260821"
