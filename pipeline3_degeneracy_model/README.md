# Pipeline 3 — degeneracy in astrocytic K⁺ buffering

A minimal model of astrocytic potassium buffering capturing the interplay between
local and long-range mechanisms, worked up as a spec-driven, test-backed,
notebook-validated reviewer-response package. Its supplementary material is
`digital_supplement/Chapter2_Digital_Supplement.pdf`.

## Two datasets that must not be conflated

`AGENTS.md` states the distinction this pipeline is built around, and it is worth
repeating here:

**Legacy historical assets** — `data/1_Initial_xp_fit/*.db`,
`data/1_Initial_xp_fit/*_TRACES.csv`, and the threshold CSV. These are historical
Optuna fitting artifacts. Useful for provenance, structural-confounding checks and
provisional mechanism summaries, but they are *not* the reviewer-facing dataset.

**The ATF dataset** — `data/2_K+ Pumps Data/*.atf`. This is the reviewer-facing
experimental basis for step 02 and all downstream multi-sweep fitting. Every
ATF-derived table and figure keeps `file_id`, `region` ∈ {DH, VH}, `condition` ∈
{CONTROL, MFA, MFA_BA} and `sweep` ∈ {1…6}. DH/VH region stays a first-class
biological factor throughout.

Both datasets belong to Pipeline 1 and live there, at
`../pipeline1_operator_validation/data/`. `data/` here is a **symlink** to it, so
every path in this pipeline's code (`<root>/data/1_Initial_xp_fit`,
`<root>/data/2_K+ Pumps Data`) resolves unchanged and the single copy is shared
rather than duplicated. Git stores the symlink; on Windows, checkouts need
`core.symlinks=true` or the link arrives as a text file.

What is *not* committed is four bulk output files under `outputs/`, which the
steps regenerate; they are catalogued with checksums in `../DATA.md`.

### Known test failure

`tests/performance/test_step05_performance.py::test_step05_small_run_is_practical`
asserts a small step-05 run finishes in under 45 s. It takes roughly 105 s on a
2025 Apple-silicon laptop. The budget was calibrated on faster hardware; the work
is ODE integration, and data access accounts for 0.01 s of it. The other 136
non-notebook tests pass.

## The ten steps

Each step is a spec in `specs_roadmap/`, an implementation in `src/`, a test in
`tests/`, a notebook in `analysis/`, and outputs in `outputs/`.

| Step | Notebook | Topic |
|---|---|---|
| 00 | `00_data_provenance_audit.ipynb` | Data provenance audit |
| 01 | `01_postfit_sqlite_pipeline.ipynb` | Post-fit SQLite pipeline over the legacy studies |
| 02 | `02_rebuild_atf_thresholds.ipynb` | Region-aware ATF thresholds |
| 03 | `03_combined_identifiability_profiles_fim.ipynb` | Identifiability profiles and Fisher information |
| 04 | `04_cell_specific_six_sweep_fitting.ipynb` | Cell-specific six-sweep fitting |
| 05 | `05_mechanistic_decomposition.ipynb` | Mechanistic decomposition |
| 06 | `06_predictive_validation_and_perturbation.ipynb` | Predictive validation and perturbation |
| 07 | `07_assumption_sensitivity.ipynb` | Assumption sensitivity |
| 08 | `08_parameter_plausibility_and_constrained_reruns.ipynb` | Parameter plausibility, constrained reruns |
| 09 | `09_reviewer_response_synthesis.ipynb` | Reviewer-response synthesis |

Exploratory notebooks that predate the numbered sequence are in `analysis/` too
(`astro_atf_analysis_improved_sectioned.ipynb`, the barium and baseline-sweep
notebooks, and the executed smoke run).

## Layout

| Path | What it is |
|---|---|
| `src/` | 33 modules — model, ATF I/O and features, identifiability, mechanisms, the step implementations, contracts and provenance. |
| `analysis/` | The step notebooks plus the manuscript PDF. |
| `specs_roadmap/` | Per-step specs, the reviewer-response implementation spec, and the critique-handling notes. |
| `outputs/` | Step outputs, acceptance and integration pytest logs, executed notebooks. |
| `tests/` | The test suite. `pytest.ini` is at the root. |
| `digital_supplement/` | Chapter 2 digital supplement. |
| `AGENTS.md` | The development rules this pipeline was held to. |

## Running it

```bash
pip install -r requirements.txt
pytest                       # the suite that gates every claim
```

Then run the notebooks in numeric order. Three rules from `AGENTS.md` govern
changes: specs are updated before code; a figure or table is not ready until its
matching test passes; and anything that cannot be reproduced from a documented
source stays labelled `unresolved` rather than being quietly assumed.
