# Astrocytic potassium-buffering dynamical analysis

This project reproduces and extends the dynamical-systems analysis of the uploaded minimal astrocyte potassium-buffering model.

## Scope

The pipeline analyzes two mathematically related formulations:

1. **Original pulse model** in pathway-contribution coordinates `(V_a, DeltaK_a,t, DeltaK_a,s, K_g)`.
2. **Transformed source-to-syncytium model** in `(V_a, DeltaK_a,t, DeltaK_a,s, Y)`, where `Y = K_g + beta_a DeltaK_a,s`, with optional compensated fading-memory rate `lambda_s`.

The ungated GHK gap current remains in the membrane equation. The delayed long-range redistribution flux is `J_s = alpha_s DeltaK_a chi(DeltaK_a,t) I_K,gap`.

## Reproduce

```bash
cd astrocyte_model_report
./run_all.sh
```

The project is self-contained for the six bundled representative configurations. When the full uploaded analysis package is available, it is read from the default location below so that the representatives can be reconstructed directly from the source tables:

```text
/mnt/data/astro_pkg/astrocyte_dynamical_analysis_package
```

The location can be overridden with:

```bash
export ASTRO_PACKAGE_DIR=/path/to/astrocyte_dynamical_analysis_package
```

If the full package is absent, `src/dataio.py` falls back to `data/selected_representative_parameters.csv`, so the delivered analyses remain reproducible.


## Outputs

- `report/astrocyte_dynamical_report.pdf`: complete scientific report.
- `report/astrocyte_dynamical_report.tex`: full LaTeX source.
- `figures/`: publication-style figures and diagnostic plots.
- `tables/`: numerical results, branch data, Jacobian checks, transition-map diagnostics, and LaTeX table fragments.
- `VALIDATION.json`: compilation, rendering, and numerical validation summary.
- `MANIFEST.csv`: complete file manifest with SHA-256 checksums.

## Main scripts

- `src/model.py`: original and transformed ODEs, stable GHK current, analytical equilibrium families, stationary-throughput reduction.
- `src/dataio.py`: representative-configuration loading and source-model import.
- `src/numerics.py`: integration, finite-difference Jacobians, transverse spectra, multi-start roots, pseudo-arclength continuation.
- `src/run_piecewise.py`: GHK identity, original equilibrium lines, pulse equivalence, intervention scenarios, vector-field atlas, structural and parameter degeneracy tests.
- `src/run_sustained_core.py`: all-root stationary-throughput enumeration and pseudo-arclength check.
- `src/run_scans.py`: biophysical interventions and one-parameter stationary-state scans.
- `src/run_refinements.py`: Family-B normal-hyperbolicity scan, JAX/finite-difference Jacobian validation, root-count transition intervals.
- `src/run_poincare_odeint.py`: repeated ideal 20/20/30-s protocol, stroboscopic map, Floquet multipliers, six-level round map.
- `src/report_assets.py`: summary statistics and LaTeX tables.

## Important limitations

- The uploaded ZIP contains processed optimization tables and executable model code, but not the raw ATF recordings. Pulse backward-compatibility is therefore evaluated against legacy simulations generated from selected optimized configurations.
- The executable optimization code sets the passive reversible potassium conductance `g_K,a` to zero, although the manuscript includes it analytically.
- Candidate folds and complex-pair crossings are numerical candidates. Formal classification requires production continuation, branch switching, and normal-form calculations.
- The source code uses milliseconds as the integration coordinate while several parameters are described in inverse seconds. The scripts convert `lambda_s` from s^-1 to native ms^-1.
