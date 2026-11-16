# Complete-data regional covariance and multidimensional operator extension

This extension **keeps the full preceding degeneracy-validation pipeline** and adds four layers:

1. complete DH/VH ZT3 K-pump feature extraction with every ATF file treated as an independent cell;
2. pooled-CONTROL and region-specific MFA/MFA+Ba covariance envelopes;
3. simultaneous 2-D/3-D virtual pharmacology operators;
4. a 2-D stimulation operator in `Kbath_middle × (eps*eps_middle)` with full-database priors.

The preceding outputs are preserved in `../base_results_v1/`. The extension outputs are written to `../results_validation/` or another configured output folder.

## Experimental policy

- Ignore filenames matching `old`.
- Treat each remaining ATF file as one independent cell.
- Retain six sweeps (50, 75, 100, 125, 150, 175 nA) as repeated measurements within each cell.
- Use the same seven-feature implementation for experiments and simulations:
  - peak depolarization;
  - rise slope and rise time;
  - plateau slope;
  - decay slope and decay time;
  - undershoot magnitude.
- Keep return slope as an auxiliary feature because it is undefined in many traces.

## Acceptance models

A Ledoit-Wolf covariance is estimated at every condition/current/scope. The primary threshold is

```text
Mahalanobis distance <= sqrt(chi-square(0.95, df=7)).
```

CONTROL is pooled across DH/VH for the prespecified primary analysis. Regional CONTROL models are still exported as sensitivity analyses. MFA and MFA+Ba use separate DH and VH models.

## Operators

### MFA

Two full Cartesian grids are evaluated from CONTROL source configurations:

```text
(gs factor, Pkgap factor)
(gs/gt ratio factor, Pkgap factor)
```

For the ratio family, the geometric mean of `gs` and `gt` is preserved:

```text
gs' = gs * sqrt(r)
gt' = gt / sqrt(r)
```

so `(gs'/gt')/(gs/gt)=r`.

### MFA+Ba

The Kir factor is added simultaneously:

```text
(gs factor, Pkgap factor, gKir factor)
(gs/gt ratio factor, Pkgap factor, gKir factor)
```

This is not a sequential MFA fit followed by a one-dimensional Kir fit. Factor 1 is present on every axis, so one-parameter and unchanged-axis cases are included.

### Stimulation

For each target current:

```text
Kbath_middle = calibrated value +/- 1 mM
epsilon_effective = eps * eps_middle in [q10, median, q90]
```

The epsilon quantiles are calculated from **all completed, non-penalty trials** in the matching old database.

## Evidence tiers reported for every grid

1. per-configuration best point: exploratory upper bound;
2. one globally shared point across source currents;
3. leave-one-configuration/current-out shared-point performance;
4. biologically anchored point (`0.30` coupling-capacity factor, and `0.10` Kir factor for Ba) where available.

## Run

Validation profile:

```bash
python run_complete_data_pipeline.py \
  --config configs/complete_data_validation.json \
  --resume
```

Full profile:

```bash
python run_complete_data_pipeline.py \
  --config configs/complete_data_full.json
```

`--resume` reuses the ATF feature/covariance layer. The robust grid runner isolates chunks in child processes and records a failed point if an ODE solve exceeds the hard timeout.

## Main scripts

- `run_complete_data_pipeline.py`: end-to-end orchestration.
- `run_complete_operator_validation.py`: complete ATF layer and 2-D/3-D simulation grids.
- `rerun_stimulation_full_db_prior.py`: replaces preliminary epsilon ranges with all-trial DB priors.
- `postprocess_complete_operator_results.py`: explicit rescoring, shared operators, anchors, and leave-one-out validation.
- `astrodeg/experimental_complete.py`: ATF processing, features, covariance models.
- `astrodeg/operators.py`: operator definitions and simulation.
- `astrodeg/operator_postprocess.py`: non-post-hoc validation layers.
- `astrodeg/robust_grid.py`: process-isolated hard-timeout execution.

## Interpretation boundary

The region-aware envelopes constrain **membrane kinetics**. They do not create a matched cell-level extracellular-potassium target. Similar model-predicted `Ko` therefore remains a model-internal functional-degeneracy criterion until cell-matched `Ko` measurements or an independent external validation design are available.
