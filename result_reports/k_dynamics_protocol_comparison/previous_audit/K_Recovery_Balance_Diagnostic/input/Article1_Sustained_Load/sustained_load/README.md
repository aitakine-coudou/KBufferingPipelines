# Sustained potassium loading: new Figure12

This is a new computational experiment added to the supplied Methods-completed article.
It replaces the optional tissue Results/Methods section. The existing Figure11 and the
completed calibrated/common-exposure potassium analysis are preserved.

## What was held fixed

The selected intrinsic configurations are D1, D2, D3 and V1 from
`tables/terminal_model_inventory.csv`. The prior selection contains three DH-like and one
VH-like implementation and remains unchanged. No MFA or barium factor is applied in the
new experiment. All intrinsic primitive parameters and each cell's volume ratio are retained.
The exact original `reference_code/astrodeg/model.py` is imported, not rewritten.

## Explicit new protocol

The same epsilon is used in every model: **0.001 per ms = 1 per s**, the runtime's nominal
coefficient. Bath concentrations5,10,15,20,25mM therefore give **epsilon × Kbath5–25mM/s**.
This fixes the units missing from the shorthand request. The real reservoir exchange remains
`epsilon*(Kbath-Ko)`, so the initial net exchange is0.2–20.2mM/s, not5–25.
This is a sustained-bath comparison, not an imposed constant net ionic flux and not a
frequency-to-neuronal-input conversion.

The primary relaxation is `lambda_s=1/300 per s` (converted to per ms in the unchanged RHS),
reusing the previous sustained structural-audit choice. Times1800 and7200s are sensitivity
settings. The previous checks establish their finite-protocol use, not guaranteed high-load
stability. The main window is180000ms;900000ms is a separate persistence extension.
The bath is on fromt=0 and never switches off. Initial voltage is-89mV, concentrations135/4.8mM,
and T=S=Y=0. This is not a pre-equilibrated baseline; separate4.8mM controls document the
initialization component. Each load is a new initial-value simulation, not the next step in a ramp.

## Results and interpretation

- D1 and D3 recruit by the tested15mM level; D2 by10mM; V1 at every tested level.
- At25mM all four are fully recruited, but their potassium trajectories remain different.
- D1 and D3 show post-peak adaptation during continuing exposure; V1 reaches an early
  concentration plateau; D2 continues to accumulate intracellular potassium.
- Relative late K ordering changes with loading. There is no universal DH/VH ranking.
- In the900000ms extension, D2 reaches the previously used Ka400mM screening boundary at
  about433853ms with20mM bath and317616ms with25mM bath. Output is censored at that event.
  This is a model-domain boundary, not biological death and not a failed earlier pulse fit.
- The largest primary-window K change between the selected relaxation settings is about0.0062mM.
- These are four model implementations; no regional population p-value or biological confidence
  interval has been calculated.

The results support a dependence on the **whole local–distal strategy**, not an isolated causal
attribution to Kir expression. Distal current/transfer, conversion coefficients, recruitment
threshold and intrinsic geometry also differ. Under sustained bath, a post-peak decrease is
adaptation to an ongoing source; it is not the washout recovery time of the preceding experiment.

## Files

- `protocol.json`: complete numerical design and source identity hashes.
- `trajectories.csv.gz`: all recorded state/current/flux/gate histories, including controls and sensitivities.
- `kinetic_features.csv`: primary and extended-horizon features; incomplete windows remain explicit.
- `primary_comparison_table.csv`: main20-run summary.
- `run_status.csv`: solver outcomes and censoring events.
- `simulation_parameters.csv`: exact decoded parameters used in every run.
- `DH_minus_VH_feature_contrasts.csv`: named implementation contrasts, not inferential statistics.
- `matched_basal_reference_contrasts.csv`: initialization-control comparisons.
- `lambda_sensitivity.csv`: matched-time deviations from the300s setting.
- `numerical_agreement_checks.csv`:20 tighter-tolerance and4G/Y comparison integrations.
- `analysis_summary.json`: counts and main audit outcomes.
- `figure_panel_ledger.csv`:24new panel records, data paths, script and hashes.
- `results_addition.tex` / `methods_addition.tex`: exact inserted scientific text.
- `master_addition.diff`: limited manuscript patch.

## Reproduce

From the bundle root:

```bash
# Check inputs without integrating.
python scripts/sustained_load_analysis.py --check-only

# Repeat ONLY the new sustained experiment;96recorded integrations.
python scripts/sustained_load_analysis.py

# Draw from saved new tables; no integration.
python scripts/plot_sustained_load.py

# Compile current manuscript and the dedicated report; no integration or plotting.
python scripts/build_sustained_load.py

# Check the new numerical/reporting contract.
python -m pytest -q tests_sustained
```

`mock_article.tex` remains the manuscript master. `methods.tex` is a reading fragment exported
by the new build. Earlier reports/manifests are retained as records of their own editions; use
the new change log and preservation manifest for this addition. Do not invoke an older
Results-splicing script over the current master.

## Validation boundary

This task performs a new bounded experiment on the supplied model equations. It does not
correct or revalidate the independently managed historical pipeline. Numerical agreement
checks pertain to the new trajectories and coordinate implementation. Old laboratory/source
TO_VERIFYitems remain as they were; the deferred tissue M19 note is superseded by the new
sustained-load Methods, not by a completed tissue validation.
