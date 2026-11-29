# K-buffering pipelines

Analysis pipelines and result reports from a doctoral thesis on **astrocytic
potassium buffering** — how astrocytes clear extracellular K⁺, how local and
long-range mechanisms trade off against each other, and how that balance shifts
between dorsal and ventral hippocampus and under pilocarpine.

Three pipelines, developed separately and aggregated here, plus the report
packages produced along the way.

| | Pipeline | Works on | Entry point |
|---|---|---|---|
| 1 | [Model validation](pipeline1_operator_validation/) | Model structure, degeneracy and identifiability, validated against the complete K-pump dataset | `pipeline/run_complete_data_pipeline.py` |
| 2 | [Population analysis](pipeline2_population_analysis/) | The experimental cohort — Control vs pilocarpine, ZT3/ZT8/ZT15, DH vs VH | `analysis/run_full_dataset.sh` |
| 3 | [Neuro-glia model](pipeline3_degeneracy_model/) | Resting-state degeneracy in a neuron–astrocyte model, parameter-space exploration and ionic-current analysis (this pipeline has been co-developped with Gianmarco Cafaro) | `visualize_resting_only.py` |
| — | [Result reports](result_reports/) | Eleven self-contained report packages from successive stages | each package's own README |
| — | [Digital supplement](digital_supplement/) |Digital supplement of Pipeline 1 | |

Every directory has a README explaining what is inside and how to run it. Start
there rather than here.

## Getting oriented quickly

- **To read the science**: `result_reports/README.md` indexes all eleven report
  packages and names the PDF to open first in each.
- **To re-run an analysis**: the pipeline README's *Running it* section.
- **To find a missing data file**: [`DATA.md`](DATA.md).

Two reports ship offline interactive explorers — open
`result_reports/k_constellation_landscape/K_Constellation_Explorer.html` or
`result_reports/k50_nonzero_kir_zt/ZT_Constellation_Explorer.html` in a browser.
They embed their own data and need no network.

## Data

Code, configurations, tests, figures and report documents are all committed, and
so is the raw experimental data the modelling rests on. It belongs to Pipeline 1
and lives at `pipeline1_operator_validation/data/`:

- **18 Optuna SQLite databases** of simulated fits (611 MB), 50–175 nA across
  CONTROL, MFA and BARIUM.
- **37 K-pump ATF recordings** (508 MB), with DH/VH region and
  CONTROL/MFA/MFA_BA condition per file.

Pipeline 3 uses its own `data/` directory, containing simulation parameters and extracted features in `.txt` files.

Five of those files sit above GitHub's 50 MB advisory threshold and none near its
100 MB hard limit, so there is no Git LFS to install — a plain `git clone` gets
everything, it is just a ~2.4 GB clone.

Two things remain outside: the population cohort's raw recordings for Pipeline 2
(35 GB, too large for git on any policy) and 22 bulk output files the pipelines
regenerate. [`DATA.md`](DATA.md) catalogues each with path, size and sha256;
`data_manifest.csv` is the machine-readable form. The cohort recordings need a
download link filled in — marked `<ADD PUBLIC DRIVE LINK>` in `DATA.md`.

## Caveats worth carrying

Several packages are deliberately explicit about what they do *not* establish —
projections without interpolated surfaces, model-input hypotheses rather than
inferred neuronal K⁺ release, a population protocol catalogue still marked
`[TO VERIFY]`, and physical mM and absolute resting K that are not certified.
Each package's README states its own limits. Read them before quoting numbers.
