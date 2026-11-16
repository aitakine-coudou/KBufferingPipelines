# Numerical and reporting checks

## Scope

This is a new, explicitly parameterized model experiment. It is not an experimental reanalysis,
new cell-selection procedure, restoration of an old pipeline overlay, or edit to the manuscript.
The gK=5 variants and ZT parameter mappings have not been newly validated against membrane data.

## Production status

- 2,560 intervention/preparation/restoration records with passive gK=0.
- 2,560 with passive gK=5.
- 4,160 ZT, mapping, protein-endpoint, preparation and pure-gap comparator records.
- **9,280 complete protocol records**, all with `event=none` and the intended observation horizon.
- Repeated controls across mappings are bookkeeping replications, not additional biological information.
- No original regional model label was changed. All20 baseline model identities remain included.
- Remaining Kir fractions are strictly positive: 1,0.6,0.3,0.1,0.03,0.01.

## Numerical comparisons

Fourteen retained independent settings were checked with tighter Radau and/or literal cumulative
G-coordinate replays. The largest extracellular-potassium discrepancy was
**1.8989496730625888e-6mM**. The largest voltage discrepancy was approximately4.15e-6mV.

One stringent physical-coordinate Radau ZT15/V8 check exceeded the 250,000-RHS budget.
The same setting was then successfully checked using the literal cumulative coordinates and
Radau with rtol1e-9/atol1e-11. Both the failed check attempt and the successful comparison are
recorded. It was not a failure of the production trajectory and was not silently omitted.
The retained comparison settings are distinct from the number of solver attempts, since an
initial diagnostic script stopped before saving and some comparisons were rerun.

Main runs use LSODA, rtol1e-8, atol1e-10, max internal step250ms, saved step100ms.
Tighter physical-coordinate checks use rtol1e-10/atol1e-12 and max step100ms.

The unchanged gK=0 CONTROL output was also compared with the supplied previous analysis:
520 matched records have identical checked peak, baseline, amplitude, endpoint, direct recovery,
EF and exposure values, including identical missingness patterns.

These comparisons do not certify biological parameter values, long-time stability, or every
possible initial condition. The 300-s preparation sensitivity remains a finite initialization
experiment, not a proof of a common equilibrium.

## Evidence and parameter integrity

The decoded Coupling.csv exactly matches Git blobSHA
`0ef7f3bfe8f96d344ee103b59d014e3a939c6386`. All69 observations are retained.
The reported ratios are descriptive raw geometric-mean ratios, not a rerun of published Bayesian
estimation. Original model/input hashes are preserved in `evidence/unchanged_source_files.csv`.

Tests ensure: a true0.5 effective-Pgap factor; independent passive and Kir currents; no zero Kir;
all20 model identities; six-level coverage; matched ZT3/CONTROL; no inventedZT8 protein factor;
alternative mapping applied to only its specified parameter; retained missing recovery;
frozen positive-definite distance rulers; pair denominators; positive energy distances;
state-restoration definitions; model-reference support; and preservation of the zero selected
baseline-near/mechanism-far pairs under the prespecified strict rule.

## Automated and layout result

`python -m pytest -q tests` completed with **35 passed**.
The tests read saved outputs and do not integrate an ODE.

- Integrated report:21pages.
- Strong-coupling figure book:7pages.
- ZT three-dimensional figure book:6pages.
- Supplementary figure book:10pages.
- 39 scientific plots are available as individualPDF andPNG files.
- The offline viewer JavaScript passed `node --check`; a browser runtime was not independently
  certified. A2-D view is included for systems without WebGL.

All report and figure-book pages were rasterized and reviewed in contact sheets, with representative
3-D axes, tables, legends and figure pages inspected at larger scale. Plot hashes and vertical-axis
labels are tested. No standalone font files are distributed.

The reporting ZIP was tested after a clean extraction without the heavy trajectory directories.
Figure rebuilding reads included tables only. Numerical reruns require the documented optional
trajectory archives or new execution in a distinct namespace.
