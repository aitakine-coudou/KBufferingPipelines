# Stage 3.3.7 build and validation report

**Release:** `3.3.7-acceptance-profile-signature`

## What was actually tested

### 1. New regression suite

`tests/test_stage337_profile_signature.py`: **35/35 passed**.

Latest pre-package run: approximately 22 seconds with one numerical-library thread. The suite covers independent experimental-condition sampling, repeated sweeps, original GEE/slope equivalence, delta/DDD sign and algebra, conditional missingness, finite-subspace legacy Mahalanobis calculations, nonnested strict/predictive radii, overlap acceptance, physical failures, source/current integrity, no parent exclusion, fixed operators, classifier-independent ranking, exact identity/zero-Kir ray handling, sidecar/input/result hash changes, H0–H3 comparison, retaining signature-compatible alternatives, visual review bookkeeping, classifier joins, fixed-ray source robustness, sequential parameter composition, and complete-source sequential Barium QC with PENDING human decisions.

The ODE interface in the sequential unit test is a deterministic fake runtime. This tests composition/reference-state logic; it does not validate numerical integration of the actual new-Mac Stage-3.3.6 runtime.

### 2. Direct verification against the uploaded original statistical script

The build read the supplied original `source_scripts/astro_kpump_atf_analysis.py`. Only its statistical function and contrast-vector helper were extracted for verification; the notebook-like script was not executed wholesale.

The new GEE group slopes were compared with the original implementation on the experimental feature table present in the uploaded original pipeline ZIP. Maximum absolute differences across the six condition×region slopes:

| Feature | Maximum absolute difference |
|---|---:|
| Peak depolarization | 4.44 × 10^-16 |
| Plateau level | 4.44 × 10^-16 |
| Stimulation-end depolarization | 0 |
| Rise time constant | 1.39 × 10^-17 |

The matched working correlation was Exchangeable. Sweep encoding and DH-minus-VH orientation were preserved.

### 3. Real experimental cluster bootstrap

A 2,000-draw experimental signature bootstrap ran successfully on the uploaded experimental snapshot:

- 35 independent cells;
- 210 cell-current rows;
- independent condition groups;
- all six repeated sweeps retained within resampled cells;
- primary peak and secondary signature targets produced;
- all three correlated amplitude-contrast covariance sensitivities available.

This snapshot contains missing plateau measurements. They were handled by feature-wise GEE refitting, not imputed from peak or another amplitude feature. The numerical target values are not substituted for the potentially newer table on the user's workstation. The software recomputes targets from that actual table.

See `ORIGINAL_STATISTICS_EQUIVALENCE.json` for the machine-readable audit.

### 4. Installer and command-line integration

A synthetic directory fixture with the required installed-pipeline markers was used to test:

- installer dry-run;
- installation with no old file modified;
- idempotent installation;
- refusal to overwrite a differing existing file;
- complete no-new-ODE command-line sequence: preflight → experiment → rescore → hypotheses → review → sensitivity → ray-loso → report;
- verified rescoring resume;
- all new command help interfaces;
- rejection of a changed sidecar after freezing the input contract.

The synthetic source panel has six model sources, not the user's 20-source scientific result. These integration outputs are not presented as biological evidence.

### 5. Runtime environment and syntax

Executed in this build environment:

```text
Python 3.13.5
NumPy 2.3.5
pandas 2.2.3
SciPy 1.17.0
statsmodels 0.14.6
scikit-learn 1.8.0
Matplotlib 3.10.8
pytest 9.0.2
```

Every packaged Python file also passed Python-3.12 grammar parsing. This is syntax compatibility, not a claim of execution on the user's Python-3.12/macOS stack. Run the supplied tests in the existing `astro33` environment before real analysis. Do not upgrade that environment merely to reproduce these build version numbers.

## What was NOT tested or claimed

The current runtime did not contain the exact generated Stage-3.3.6 source bundle and full workstation outputs. Therefore the build does **not** claim:

- rerunning the old 79-test suite on that unavailable exact installation;
- end-to-end rescoring of the user's millions of convergence rows;
- reproduction of the user's complete 20-source outcomes;
- new-Mac numerical equivalence of ODE replays;
- successful biological validation of any operator hypothesis;
- independent experimental confirmation from reused data.

The additive package has explicit schema, count, alias, hash and numerical-baseline checks so these assumptions are tested visibly on the workstation. The optional ODE stages import the installed runtime rather than substituting a reconstructed model.

## Release boundary

Ready for additive installation, workstation regression tests, and the staged read-only acceptance/signature analysis. New ODE traces/sequential Barium require separate explicit approval. Final operator architecture and any heavy search remain human-reviewed decisions.
