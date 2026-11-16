# Potassium recovery under a sustained bath — diagnostic, not manuscript replacement

Read `Recovery_Balance_Report.pdf` first. The separate two-page graphical diagnostic is
`figures/Sustained_Bath_Recovery_Diagnostic.pdf`.

## Result in one sentence

The exact cumulative flux balance is retained in the supplied model: extracellular K falls
when volume-scaled local uptake exceeds continuing bath replenishment, while distal export
supports that uptake through the intracellular balance. A weaker external exchange and
sufficient recruitment memory recover a pronounced decline with the same four intrinsic
models. They do not impose a common physiological setpoint.

## Evidence and boundary

The 52 new main diagnostic integrations hold the four prior selected CONTROL parameterizations
fixed. No fitting, drug transformation, source reclassification, intrinsic parameter correction,
or manuscript edit is performed. They compare lambda=0 with the actual compensated generic
formulation and explicitly vary the common external epsilon and previously used memory times.

The original Figure12 regime used epsilon=0.001/ms (=1/s). A new exploratory regime uses
0.000003/ms (=0.003/s), with constant baths5,10,15,20,25mM and memory7200s. The bath never
turns off. Therefore its gross epsilon*B range is0.015–0.075mM/s, NOT the original5–25mM/s.
This is a deliberate boundary-condition diagnostic, not an inferred biological coefficient.
Time is the supplied model's ms; the lower-source tests run to36000000ms (10hours).
The high-source comparison is limited to900000ms or the original concentration/voltage screen.

The only altered model options are the declared constant bath and pathway memory, plus the
external epsilon. Each model's intrinsic parameters and volume ratio remain unchanged.
The exact original astrodeg/model.py is supplied byte-for-byte. The integration coordinates
(V,X,Ko,T) are an invertible rearrangement at constant volume ratio; their vector field is
computed from the unchanged `components` function and checked algebraically.

## Four explicit stationary-throughflow solutions

At B=25mM,epsilon=0.003/s,tau=7200s, the verified stationary Ko values are:
D1=6.414541mM,D2=6.703487mM,D3=4.972485mM,V1=3.559889mM.
These are roots of the full generic RHS with negative real local eigenvalues, not merely
last-sample values. The long trajectories approach their physical concentrations. Pathway
memory converges on its own slow timescale after concentrations have effectively settled.

V1 starts at4.8mM above its new weak-source steady concentration and does not show a
stimulus-evoked overshoot. D1–D3 show post-peak decline for the B=25 example. Not every
low-load curve opens the gate or reaches a verified throughflow state in the displayed window.

## Files

- `outputs/dynamic_checks.csv`: all52 main initial-value cases, including failures to settle
  and physical-screen censoring; times, gates, concentrations and signed fluxes.
- `outputs/diagnostic_trajectories.csv.gz`: full sampled physical/pathway/current/flux histories.
- `outputs/recovery_example_summary.csv`: four25mM weak-exchange examples and root agreement.
- `outputs/verified_flow_equilibria.csv`: stationary states, flux balances, residuals and local
  eigenvalue maxima for the four examples.
- `outputs/epsilon_lambda_roots.csv`: scanned roots for12 epsilon/memory combinations per
  model; some are unstable. A grid/bracket scan is not a global branch-exhaustiveness proof.
- `outputs/equilibrium_scan.csv`: initial300s-memory root scan; do not mistake its candidate
  equilibria for reached stable states.
- `outputs/positive_throughflow_K_lower_bounds.csv`: necessary lower concentration bounds
  for the stated positive-flow branch, not biological resting values.
- `outputs/validation_checks.csv`: seven completed tighter/independent trajectory checks,
  four coordinate checks and four strong-source cumulative/generic comparisons.
- `input/Article1_Sustained_Load/`: minimal exact input files, including model code and selection.
- `SOURCE_MANIFEST.csv`: source ZIP members and hashes.
- `analysis/`: analysis, plotting and verification scripts.
- `tests/`: ten completed balance/reporting tests, not a biological validation suite.

The original preprint Figure10 page18 varied parameterizations and initial conditions. Its
colour bar reports bath concentration in mM; the complete original figure generator and
parameter table remain [TO VERIFY]. This diagnostic does not assert numerical replication
of its time scale or input choices.

## Numerical checks

Tighter LSODA checks completed for all four weak-source25mM trajectories. Radau checks
completed for D1–D3. Maximum saved-time Ko discrepancy among these seven checks is about
4.14e-6mM. Tight Radau/BDF attempts for V1 exceeded the execution budget and are not reported
as passed; V1 is checked with tighter LSODA, the independent steady-state root and the exact
coordinate relation. All four reported roots have full-RHS residual below1e-11 and negative
real eigenvalue maxima. Ten tests passed.

The mathematical reduction in `scalar_equilibrium.py` applies to the archived gk=0,
positive-uptake branch and verifies roots in the full original RHS. Its scalar bracket grid
can miss tangent branches; no exhaustive bifurcation classification is claimed.

## Reproduce

From the extracted directory, install the reporting/numerical dependencies recorded in
`environment.json` in an appropriate local environment. No package installation modifies the
upstream pipeline. The scripts use NumPy, pandas, SciPy, Matplotlib, PyMuPDF and pytest.

```bash
# Tests use existing outputs only.
python -m pytest -q tests

# New diagnostic ODE runs only; do not run merely to view a PDF.
python analysis/run_checks.py
python analysis/scalar_equilibrium.py
python analysis/check_lambda_roots.py
python analysis/validate_and_summarize.py

# Figures from saved results only.
python analysis/plot_diagnostic.py

# Standalone note only; no article master is touched.
pdflatex -interaction=nonstopmode -halt-on-error Recovery_Balance_Report.tex
pdflatex -interaction=nonstopmode -halt-on-error Recovery_Balance_Report.tex
```

Use explicit single-thread numerical-library settings if required by the local environment.
The report embeds new diagnostic panels; it does not overwrite Article1 Figure12.

## Source interpretation

The supplied integrated report, sections3.6–3.8, gives the cumulative and compensated
physical balances. The preprint page18 supplies the historical Figure10 and its stated bath
range. The generic model here is the compensated implementation in the actual current bundle,
not the earlier experimental variant adding -lambda*S only to the spatial equation.

Official numerical API references used:
- https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.solve_ivp.html
- https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.brentq.html

No external biological assumption is needed for the algebraic throughflow conditions or the
model-specific positive-flow lower bound derived in the note. Neither constitutes a measured
physiological baseline.
