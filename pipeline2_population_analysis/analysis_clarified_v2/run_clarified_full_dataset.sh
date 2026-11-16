#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'EOF'
Usage:
  ./run_clarified_full_dataset.sh \
    --base-pipeline /path/to/K_BUFFERING_FULL_DATASET_PIPELINE \
    --data-root "/path/to/Kabeer_data" \
    --run-root /path/to/new_final_run \
    [--bootstrap 20000] [--seed 20260902] [--python /path/to/python]

This runner uses one explicit production Python for the PXP engine and DAT-first raw
physiology, applies PXP historical calibration to DAT, excludes 100 Hz from
primary K robustness, permits one usable trial, and enforces the clarified
cohort/QC ledger.
EOF
}

BASE=""; DATA=""; RUN=""; BOOT=20000; SEED=20260902; PYTHON=""
ORIGINAL_ARGS=("$@")
while [[ $# -gt 0 ]]; do
  case "$1" in
    --base-pipeline) BASE="$2"; shift 2;;
    --data-root) DATA="$2"; shift 2;;
    --run-root) RUN="$2"; shift 2;;
    --bootstrap) BOOT="$2"; shift 2;;
    --seed) SEED="$2"; shift 2;;
    --python) PYTHON="$2"; shift 2;;
    -h|--help) usage; exit 0;;
    *) echo "Unknown argument: $1" >&2; usage; exit 2;;
  esac
done
[[ -n "$BASE" && -n "$DATA" && -n "$RUN" ]] || { usage; exit 2; }
BASE="$(cd "$BASE" && pwd)"
DATA="$(cd "$DATA" && pwd)"
[[ ! -e "$RUN" && ! -L "$RUN" ]] || { echo "STOP: run destination already exists: $RUN" >&2; exit 2; }
mkdir -p "$(dirname "$RUN")"
RUN="$(cd "$(dirname "$RUN")" && pwd)/$(basename "$RUN")"
case "$RUN" in "$BASE"/runs/*) ;; *) echo "STOP: fresh run must be under $BASE/runs" >&2; exit 2;; esac
SELF="$(cd "$(dirname "$0")" && pwd)"
PYTHON="${PYTHON:-$BASE/.venv-r2/bin/python}"
[[ -x "$PYTHON" ]] || { echo "STOP: explicit production Python is not executable: $PYTHON" >&2; exit 2; }
mkdir "$RUN"
export PYTHONPATH="$BASE/src${PYTHONPATH:+:$PYTHONPATH}"
export PYTHONDONTWRITEBYTECODE=1
export MPLBACKEND=Agg
KBUFFER=("$PYTHON" -m kbuffer_full)
mkdir "$RUN/provenance"
printf '%q ' "$0" "${ORIGINAL_ARGS[@]}" > "$RUN/provenance/command.txt"
printf '\n' >> "$RUN/provenance/command.txt"
echo "Run log: $RUN/provenance/run.log"
exec >> "$RUN/provenance/run.log" 2>&1
STAGE="provenance"
trap 'result=$?; trap - EXIT; "$PYTHON" -m kbuffer_full.run_lifecycle finish --run-root "$RUN" --exit-code "$result" --stage "$STAGE"; exit "$result"' EXIT
"$PYTHON" -m kbuffer_full.run_lifecycle start --run-root "$RUN" --base "$BASE" --clarified "$SELF"
STAGE="production_environment"
"$PYTHON" -c 'import numpy, pandas, scipy, matplotlib, statsmodels, sklearn, docx; print("Production numerical imports: PASS")'

mkdir -p "$RUN"/{00_scan_raw,00_preflight,01_pxp_extracted,01_dat_raw,01_abf_audit,01_calibration_provenance,01_dat_calibrated,01_extracted_clarified,01_final_preflight,03_robustness_clarified}

# 1. Fresh scan: required because 240430 and 240502 were added after the old run.
STAGE="scan"
"${KBUFFER[@]}" scan --data-root "$DATA" --output "$RUN/00_scan_raw"

# 2. Freeze Kabeer/acquirer decisions into the current live scan.
STAGE="manifest"
"$PYTHON" "$SELF/scripts/apply_clarified_ledger.py" \
  --scanned-manifest "$RUN/00_scan_raw/cohort_manifest.csv" \
  --clarified-ledger "$SELF/config/Cohort_Final.csv" \
  --data-root "$DATA" \
  --output "$RUN/00_preflight/cohort_manifest.csv" \
  --audit "$RUN/00_preflight/source_path_audit.csv"
cp "$SELF/config/"*.csv "$RUN/00_preflight/"
cp "$SELF/config/K_BUFFERING_FINAL_CLARIFIED_DATA_LEDGER.xlsx" "$RUN/00_preflight/"

# 3. Existing PXP extraction: calibration history/stored K and raw PXP fallback.
STAGE="pxp_extraction"
"${KBUFFER[@]}" extract \
  --data-root "$DATA" \
  --manifest "$RUN/00_preflight/cohort_manifest.csv" \
  --timing "$BASE/config/timing_overrides.csv" \
  --qc "$BASE/config/manual_qc.csv" \
  --output "$RUN/01_pxp_extracted"

# 4. DAT-first experimental physiology for four primary K protocols.
STAGE="dat_extraction"
"$PYTHON" "$SELF/scripts/extract_dat_primary_protocols.py" \
  --data-root "$DATA" \
  --manifest "$RUN/00_preflight/cohort_manifest.csv" \
  --qc-rules "$SELF/config/QC_Rules.csv" \
  --output "$RUN/01_dat_raw"
STAGE="abf_audit"
"$PYTHON" "$SELF/scripts/audit_abf_sources.py" \
  --data-root "$DATA" --manifest "$RUN/00_preflight/cohort_manifest.csv" \
  --output "$RUN/01_abf_audit"

# 5. Recover PXP calibration/zeroing provenance, then apply it to DAT raw waves.
STAGE="calibration_provenance"
"$PYTHON" "$SELF/scripts/extract_calibration_provenance.py" \
  --data-root "$DATA" \
  --manifest "$RUN/00_preflight/cohort_manifest.csv" \
  --output "$RUN/01_calibration_provenance"
STAGE="dat_calibration"
"$PYTHON" "$SELF/scripts/calibrate_dat_from_history.py" \
  --manifest "$RUN/00_preflight/cohort_manifest.csv" \
  --dat-traces "$RUN/01_dat_raw/dat_trace_features.csv" \
  --equations "$RUN/01_calibration_provenance/calibration_equations.csv" \
  --zeroing "$RUN/01_calibration_provenance/pxp_zeroing_operations.csv" \
  --calibration-segments "$SELF/config/Calibration_Segments.csv" \
  --output "$RUN/01_dat_calibrated"

# 6. Source reconciliation. Legacy domain names are retained for compatibility;
#    source/provenance columns identify DAT versus PXP contributions explicitly.
STAGE="reconciliation"
"$PYTHON" "$SELF/scripts/reconcile_sources.py" \
  --manifest "$RUN/00_preflight/cohort_manifest.csv" \
  --pxp-extracted "$RUN/01_pxp_extracted" \
  --dat-traces "$RUN/01_dat_raw/dat_trace_features.csv" \
  --calibrated-dat-traces "$RUN/01_dat_calibrated/calibrated_dat_trace_features.csv" \
  --output "$RUN/01_extracted_clarified"

# 7. Fail closed. No final statistics are run unless all frozen and automated
#    gates pass. Warning-only noise does not erase genuine measurement failures.
STAGE="real_data_preflight"
"$PYTHON" "$SELF/scripts/final_preflight.py" \
  --manifest "$RUN/00_preflight/cohort_manifest.csv" \
  --reconciled "$RUN/01_extracted_clarified" \
  --output "$RUN/01_final_preflight"

# 8. Short smoke analysis, then final fixed-seed analysis.
STAGE="smoke_statistics"
"${KBUFFER[@]}" analyze --input "$RUN/01_extracted_clarified" --output "$RUN/02_analysis_smoke" --bootstrap 500 --seed "$SEED"
STAGE="full_statistics"
"${KBUFFER[@]}" analyze --input "$RUN/01_extracted_clarified" --output "$RUN/02_analysis" --bootstrap "$BOOT" --seed "$SEED"

# 9. Enhanced non-100-Hz robustness with protocol list, R² and LOO sensitivity.
STAGE="robustness"
"$PYTHON" "$SELF/scripts/analyze_robustness_non100hz.py" \
  --protocol-features "$RUN/01_extracted_clarified/all_protocol_features.csv" \
  --output "$RUN/03_robustness_clarified" --bootstrap "$BOOT" --seed "$SEED"

# 10. Final input/output manifest; start/failure software provenance was recorded above.
STAGE="final_provenance"
"$PYTHON" --version > "$RUN/provenance/python_version.txt"
"$PYTHON" -m pip freeze > "$RUN/provenance/environment_freeze.txt"
cp "$SELF/VERSION.json" "$RUN/provenance/"
find "$RUN/00_preflight" "$RUN/provenance" -type f -print0 | sort -z | xargs -0 shasum -a 256 > "$RUN/provenance/SHA256SUMS.txt"

cat <<EOF

SUCCESS: clarified full-dataset analysis completed.
Final preflight: $RUN/01_final_preflight/FINAL_PREFLIGHT_STATUS.json
Main analysis:   $RUN/02_analysis/ANALYSIS_SUMMARY.json
Robustness:      $RUN/03_robustness_clarified/ROBUSTNESS_SUMMARY.json
EOF
