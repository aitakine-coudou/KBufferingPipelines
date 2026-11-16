# Full Kabeer extracellular-K⁺ analysis pipeline

Version: `2026.08.21`

This package generalizes the validated ZT3 PXP analysis to the complete Control/Pilocarpine × ZT3/ZT8/ZT15 dataset. It preserves the inferential design developed for EF, robustness, resilience, vulnerability, biological variability, technical-repeat variability, and healthy-reference distributions.

## 1. Statistical design implemented

- The **animal** is the biological replicate.
- Trial 1 and Trial 2 quantify repeatability; they are aggregated before between-animal inference.
- DH and VH are paired only within the same animal.
- Control and pilocarpine animals are independent cohorts.
- Primary EF is:

  \[
  EF=\frac{R_{25-75}}{C_{75-25}}.
  \]

- Statistical inference uses `log(EF)`.
- Major effects include whole-animal bootstrap intervals and exact small-N randomization tests where applicable.
- Cross-ZT confirmatory inference uses each complete animal's paired regional contrast:

  \[
  D_i=\log(EF_{VH,i})-\log(EF_{DH,i}),
  \]

  followed by an independent-cohort `Condition × ZT` model.
- A row-level `Condition × Region × ZT` model is retained as a sensitivity analysis, not the primary cross-ZT test.
- Voltage-domain and exact historical concentration-domain analyses are run separately.

## 2. Source hierarchy

For each animal, the preferred source hierarchy is:

1. Author's stored calibrated K wave in the PXP (`ExactHistoricalK`).
2. Author's raw K-electrode PXP wave (`VoltagePXP`).
3. DAT/ABF only for audit or a separately configured fallback.

The pipeline does not impose one calibration equation on all dates. When the PXP contains a historical calibrated K wave, that stored wave is used directly.

## 3. Supported folder structure

Point `--data-root` at:

```text
/path/to/Kabeer full Data
```

That directory must contain:

```text
Control Experiment/
Epileptic Experiment/
```

Each condition contains `ZT3`, `ZT8`, and `ZT15`; direct six-digit child folders are candidate animals.

## 4. Installation

Python 3.10–3.12 is recommended. Python 3.11 or the Ubuntu 24.04 default Python 3.12 are appropriate.

### Ubuntu 24.04

```bash
sudo apt update
sudo apt install -y python3 python3-venv

cd /path/to/K_BUFFERING_FULL_DATASET_PIPELINE
./bootstrap_environment.sh
source .venv/bin/activate
export KBUFFER="$PWD/bin/kbuffer"
```

### macOS

```bash
# Install Python first only when `python3 --version` is unavailable.
brew install python@3.12

cd /path/to/K_BUFFERING_FULL_DATASET_PIPELINE
./bootstrap_environment.sh
source .venv/bin/activate
export KBUFFER="$PWD/bin/kbuffer"
```

The code is Python and does not require a C/C++ compilation step. `bootstrap_environment.sh` creates the virtual environment, installs the declared dependencies, runs a syntax/bytecode check, and verifies the local command wrapper.

The wrapper runs directly from `src`, so an editable package install is not required. To install a conventional `kbuffer` command into the active virtual environment, optionally run:

```bash
python -m pip install -e .
```

Validate the installation:

```bash
python --version
python -m compileall -q src
"$KBUFFER" --help
python -m unittest discover -s tests -v
```

## 5. Set local paths

Use quotes because the dataset folder contains spaces:

```bash
export DATA_ROOT="/absolute/path/to/Kabeer full Data"
export RUN_ROOT="$PWD/runs/full_dataset"
export KBUFFER="$PWD/bin/kbuffer"
```

Examples:

```bash
# Linux
export DATA_ROOT="/home/yourname/data/Kabeer full Data"

# macOS
export DATA_ROOT="/Users/yourname/Data/Kabeer full Data"
```

## 6. Environment and structure check

```bash
"$KBUFFER" doctor --data-root "$DATA_ROOT"
```

The command checks the two condition directories, Python/package versions, and free disk space.

## 7. Preflight scan

```bash
"$KBUFFER" scan \
  --data-root "$DATA_ROOT" \
  --output "$RUN_ROOT/00_preflight"
```

Inspect:

```bash
column -s, -t < "$RUN_ROOT/00_preflight/preflight_issues.csv" | less -S
column -s, -t < "$RUN_ROOT/00_preflight/cohort_manifest.csv" | less -S
column -s, -t < "$RUN_ROOT/00_preflight/notebook_qc_flags.csv" | less -S
```

The manifest controls biological inclusion. Important columns:

- `Include`: `True`/`False`.
- `SelectedPXP`: automatic candidate when unique.
- `PXPSelectionStatus`: `UNIQUE`, `AUTO_NONCOPY_WITH_COPY_BACKUPS`, `AMBIGUOUS_MULTIPLE_PXP`, or `NO_PXP`.
- `PXPOverride`: relative filename to set manually for ambiguous folders.
- `DefaultStimOnset_s`: date-level default timing.
- `NotebookQCFlagCount` / `NotebookQCFlags`: notebook keyword prompts for manual review; they never exclude data automatically.

Do not use `--accept-ambiguous` for the final scientific run. For an ambiguous folder such as Control/ZT8/240213, enter the reviewed PXP filename in `PXPOverride`.

Probe all PXP candidates in an ambiguous folder before choosing:

```bash
"$KBUFFER" probe-pxp \
  --folder "$DATA_ROOT/Control Experiment/ZT8/240213" \
  --output "$RUN_ROOT/00_preflight/240213_pxp_candidates.csv"
```

Prefer the file with complete standard-protocol coverage, both expected regions where recorded, and the intended final Igor analysis history. Record the chosen relative filename in `PXPOverride`; keep the candidate table in the audit directory.

## 8. Review timing and manual QC

The supplied files already encode the known `230925` exception:

```text
config/timing_overrides.csv
config/manual_qc.csv
```

Review them before the final run. Also review `00_preflight/notebook_qc_flags.csv`; those flags are prompts, not automatic exclusions. Add explicit rows rather than deleting observations in code.

`manual_qc.csv` supports wildcards (`*`) and actions `INCLUDE` or `EXCLUDE`.

## 9. Extraction run

```bash
"$KBUFFER" extract \
  --data-root "$DATA_ROOT" \
  --manifest "$RUN_ROOT/00_preflight/cohort_manifest.csv" \
  --timing config/timing_overrides.csv \
  --qc config/manual_qc.csv \
  --output "$RUN_ROOT/01_extracted"
```

Extraction is per animal and cached under:

```text
$RUN_ROOT/01_extracted/cache/<Condition>/ZT<ZT>/<DateCode>/
```

Rerunning the same command skips unchanged animals. Use `--force` only after changing extraction logic or when deliberately invalidating caches.

Inspect failures:

```bash
column -s, -t < "$RUN_ROOT/01_extracted/extraction_status.csv" | less -S
cat "$RUN_ROOT/01_extracted/EXTRACTION_SUMMARY.json"
```

The final extraction must have no unexplained `FAILED` animals. Missing DH or VH is not a processing failure.

## 10. Fast statistical smoke test

Before the final bootstrap run:

```bash
"$KBUFFER" analyze \
  --input "$RUN_ROOT/01_extracted" \
  --output "$RUN_ROOT/02_analysis_smoke" \
  --bootstrap 500 \
  --seed 20260821
```

Confirm both domains, where available:

```text
VoltagePXP/SUCCESS.txt
ExactHistoricalK/SUCCESS.txt
```

## 11. Final statistical analysis

```bash
"$KBUFFER" analyze \
  --input "$RUN_ROOT/01_extracted" \
  --output "$RUN_ROOT/02_analysis" \
  --bootstrap 20000 \
  --seed 20260821
```

Primary outputs per domain include:

- technical repeatability and approximate ICC;
- animal-level primary EF phenotypes;
- bootstrap confidence intervals for group centers;
- 80% and 95% prediction intervals for new animals;
- exact DH–VH, disease, and condition×region contrasts per ZT;
- biological-versus-technical variability decomposition;
- Wallraff amplitude-conditioned recovery layer;
- accumulation–clearance/Buskila scaling;
- animal-specific robustness slopes;
- resilience residuals and vulnerability slopes;
- integrated phenotype vectors for degeneracy analysis;
- leave-one-animal-out influence analysis;
- cross-ZT paired-regional-contrast model.

## 12. Optional one-command run

After the manifest has been reviewed:

```bash
"$KBUFFER" run \
  --data-root "$DATA_ROOT" \
  --manifest "$RUN_ROOT/00_preflight/cohort_manifest.csv" \
  --timing config/timing_overrides.csv \
  --qc config/manual_qc.csv \
  --output "$RUN_ROOT" \
  --bootstrap 20000 \
  --seed 20260821
```

For the first invocation, the staged commands are safer because they force review of ambiguous PXP candidates and cohort inclusion.

## 13. Interpretation safeguards

- `RobustnessAbsSlope = |d log(EF)/d log(relative peak)|`; smaller means more load-invariant balance.
- Resilience is amplitude-conditioned recovery, not EF.
- Vulnerability is deterioration of resilience with increasing challenge.
- Prediction intervals describe biological range; confidence intervals describe uncertainty in a population center.
- Animals missing one region contribute to marginal region summaries but not paired DH–VH contrasts.
- The full dataset contains unequal cell sizes. The pipeline reports actual `n` and does not fabricate balance by dropping valid animals.
- Candidate dates on disk are not automatically equivalent to final biological inclusion; the reviewed manifest is authoritative.

## 14. Resource behavior

PXPs can be hundreds of megabytes and may contain multi-million-point LFP waves. The runner processes one animal at a time and writes resumable caches. Do not launch many animal processes in parallel on a memory-limited workstation. Keep the source dataset unchanged and write results to a separate run directory.

## 15. Reproducibility snapshot

Archive these together after the final run:

```bash
tar -czf kbuffer_full_run_reproducibility.tar.gz \
  pyproject.toml requirements.txt config src \
  "$RUN_ROOT/00_preflight/cohort_manifest.csv" \
  "$RUN_ROOT/00_preflight/preflight_issues.csv" \
  "$RUN_ROOT/01_extracted/EXTRACTION_SUMMARY.json" \
  "$RUN_ROOT/02_analysis"
```

The source PXP/DAT/ABF files remain outside this archive because they are already preserved in the dataset tree.
