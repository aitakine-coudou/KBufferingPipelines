# Strong coupling reduction, nonzero Kir, and ZT-associated potassium dynamics

## Read first

`K50_NonzeroKir_ZT_Report.pdf` is the integrated scientific report. `Strong_Coupling_Figures.pdf`,
`ZT_Model_Figures.pdf` and `Supplementary_Figures.pdf` contain readable figure plates.
`ZT_Constellation_Explorer.html` is an offline interactive viewer with a 2-D fallback.

This is a standalone follow-up to the previous K-profile robustness analysis. The manuscript,
original pipeline, twenty model identities and original result files were not edited.

## What changed

- Effective gap permeability is multiplied by **0.5**, as requested.
- The primary MFA-like map retains the previous spatial factor `0.8669547693399716` and
  midpoint shift `8.88818612211339` mM. A **pure Pgap×0.5-only** comparison is included.
- The combined condition retains **10%** of each model's original Kir coefficient.
  Graded remaining fractions are `1, 0.6, 0.3, 0.1, 0.03, 0.01`: **never zero**.
- Passive potassium conductance is tested at native coefficients **0 and 5**. The latter is
  a documented previous demonstration choice, not a Kiani measurement or new fitted value.
  It changes the previously accepted model variant; no new voltage validation is claimed.

The original model source is copied byte-for-byte. The passive current already exists in that
source; the new wrapper supplies its value explicitly. `gK0` and `gK5` are separate result branches.
The explicit choice of 10% remaining Kir is a sensitivity setting, not an inferred barium potency.

## ZT source and interpretation

The author-deposited `Coupling.csv` from `Nari-KIANI/Glia_3740732_Data` was fetched via the GitHub
connector, decoded from the returned base64, and verified against the Git blob SHA
`0ef7f3bfe8f96d344ee103b59d014e3a939c6386`.
Its 69 records were grouped by Region and Time. The descriptive geometric mean in each group was
divided by the same region's ZT3 mean. This is **not a refit of the published Bayesian model**.
The `M` field is not silently treated as an animal identifier.

The primary hypothesis applies those ratios to Pgap and keeps functional Kir fixed, consistent
with the paper's reported absence of a detected time effect in Ba-sensitive current. This is an
explicit modelling choice, not proof of exact biological constancy. Alternatives apply the ratio
to alpha_s instead, or its square root to Pgap. Gate midpoint, gate slope and geometry remain fixed.

A separate **ZT15-only** sensitivity applies the published 27.4% VH protein increase to gKir.
This protein-to-function translation is hypothetical. The root repository did not provide the
README-mentioned `Microscopy.csv`; no ZT8 protein factor was invented.

ZT3, ZT8 and ZT15 are three independently initialized static parameter states, not a simulated
circadian oscillator or longitudinal recordings of the same experimental cells. The phase-to-phase
lines connect conditional predictions. Tissue potassium measurements were not fitted or used as
parameter factors. The same input is retained at every state.

## Input and measurements

Common input: bath `[5,10,12.5,15,20,25]` mM, epsilon `0.1/s`, 20-s preparation, 30-s input,
150-s recovery. The constant reference bath is 4.8mM. Actual source is epsilon×(bath−Ko),
not epsilon×bath alone. Original six-current CONTROL-calibrated profiles are evaluated separately.

Times are integrated in milliseconds and reported in seconds. `baseline` is mean K over the last
5s before onset; `end` is K at 180s after onset. Neither is automatically an equilibrium.
A 300-s preparation sensitivity is included for the ZT sham and25-mM experiments.

EF = accumulation/clearance = decay75–25/rise25–75; natural log. Direct t1/e, fitted tau, and
absolute clearance are separate. Missing return crossings remain missing, never zero.
The full burden metric uses all six levels. The complete kinetic metric is also reported over
10–25mM because low-load raw recovery is not defined for every model.

The analysis reproduces paired profile distance, group energy/distance distributions, load paths,
EF slopes, model-reference recovery/vulnerability, baseline-matched pair selection, graded
interventions and state-preserving restoration. Model-reference estimates are not the absent
healthy-animal reference predictions. Individual model identities and all original denominators
are retained. No new acceptance funnel or source selection was imposed.

## Files

- `evidence/`: exact deposited coupling CSV, source/hash record, raw group summaries, source notes.
- `gK0/`, `gK5/`: explicit designs, unchanged model/input copies, simulation and analysis code,
  and all repeated robustness outputs.
- `outputs/`: combined tables, ZT parameter mappings, features, paired changes, distributions,
  reporting waveforms and numerical checks.
- `figures/`: independent PDF/PNG plots and panel-to-table ledger.
- `report/`: editable report text and data used for the report.
- `analysis/`: ZT simulation, aggregate/figure/viewer/report builders, and independent checks.
- `tests/`: invariants of parameters, source evidence, numerical products and reporting.

`ZT_features.csv` has all4,160 ZT/comparator/preparation records. The full experiment has
2,560 intervention records per passive branch (5,120 total), plus4,160 additional records:
**9,280 production trajectories**. Solver-check replays are separate and are not added to this count.

## Rebuild figures and report without simulations

From the extracted package:

```bash
python analysis/plot_study.py
python analysis/build_interactive.py
python analysis/build_report.py
python -m pytest -q tests
```

These commands read included CSVs and do not integrate the model. Scientific plotting scripts do
not change classifications or original acceptance results. No TeX installation is required.

## Optional numerical rerun

Full trajectories are distributed separately because the plotting/report package needs only
saved features and compact waveforms. A numerical rerun is not required to inspect the report.

```bash
python gK0/analysis/run_experiment.py --workers 4
python gK5/analysis/run_experiment.py --workers 4
bash analysis/run_postprocess.sh
python analysis/zt_experiment.py --workers 4
python analysis/summarize_study.py
python analysis/export_plot_data.py
python analysis/validate_new_numerics.py
```

Read each CLI's `--help` and DESIGN.json before a numerical run. Checkpoint signatures include
code/design inputs and protect the new namespace. Changing a simulation source file changes its
signature. Reporting-only edits do not justify redoing earlier numerical pipelines.

## Interpretation and validation boundaries

Dye spread is not measured electrical permeability. The alternatives quantify the importance of
that mapping. There is no direct experimental resting-K target used here. Model IQRs and finite-
ensemble resampling are not animal confidence intervals. Nonlinear sensor-calibration invariance,
biological criticality and seizure risk are not inferred from EF.

The current numerical checks include independent tighter Radau integrations and literal cumulative
coordinate replays. A stringent ZT check exhausted its evaluation budget and was retried successfully
in literal coordinates; this is recorded rather than suppressed. See TEST_REPORT.md for exact outcomes.
