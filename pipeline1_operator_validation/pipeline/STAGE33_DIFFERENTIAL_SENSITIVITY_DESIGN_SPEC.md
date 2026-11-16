# Stage 3.3.6 differential-sensitivity and whole-profile audit

## 1. Inferential purpose

The completed Stage 3.3.5 convergence experiment tested a stringent hypothesis: one identical numerical operator point had to produce simultaneous DH and VH current-level acceptance. The result was asymmetric under the fixed seven-dimensional chi-square radius: many DH predictions were compatible, while the reported shared-point winners had no VH acceptance. This does not establish that no VH-compatible MFA point exists because shared-point ranking suppresses phenotype-specific optima and complementary current windows.

Stage 3.3.6 therefore performs a prespecified diagnostic hierarchy before any final heavy search is launched.

## 2. Inputs retained without modification

The analysis consumes only existing products:

1. all strict realized-Core sources (`stage33_realized_core_source_manifest.csv`);
2. each source's frozen six-current stimulation profile (`stage33_frozen_source_current_profiles.csv`);
3. the 48 complete convergence checkpoint files: 12 operator families × 4 Sobol scrambles;
4. the Stage-2 uncertainty registry, including both fixed primary and empirical LOO-CV radii;
5. the Stage-3.3 cell-level LOO classifier and bootstrap products;
6. the exact saved Stage-3.2 preferred MFA operator.

Intrinsic sources and stimulation profiles are never retuned during pharmacology.

## 3. Experimental acceptance layers

For feature vector \(F\), center \(\mu\), and shrinkage covariance \(\Sigma\),

\[
d_M(F)=\sqrt{(F-\mu)^\top\Sigma^+(F-\mu)}.
\]

### 3.1 Strict continuity benchmark

The primary criterion remains

\[
d_M \le \sqrt{\chi^2_{7,0.95}}\approx3.7506.
\]

This preserves direct continuity with the previous pipeline.

### 3.2 Predictive-compatibility diagnostic

The empirical current-, condition-, and region-specific leave-one-cell-out radius is evaluated separately:

\[
d_M \le r_{\mathrm{LOO-CV},q,c,r}.
\]

It is not substituted silently for the strict criterion. Every prediction receives strict and predictive labels:

- expected-region accepted;
- expected-region specific;
- joint/overlap;
- wrong-region only;
- outside both regions.

### 3.3 Regional density evidence

The regional Gaussian score is

\[
\ell_r(F)=-\frac12\left[(F-\mu_r)^\top\Sigma_r^+(F-\mu_r)+\log|\Sigma_r|+7\log(2\pi)\right].
\]

The expected-versus-other margin is

\[
M(F)=\ell_{\mathrm{expected}}(F)-\ell_{\mathrm{other}}(F).
\]

The log-determinant term prevents a broad covariance from winning solely because it has a large acceptance volume.

## 4. Six-current whole-profile evidence

No 42-dimensional covariance is fitted. With only a few independent experimental cells per regional perturbation group, such a covariance would be unstable.

For each fixed source and operator, six current-specific margins are combined as a transparent composite:

\[
M_{\mathrm{equal}}=\frac{1}{6}\sum_{c=1}^{6}M_c.
\]

This equal-current composite is primary.

A declared sensitivity score downweights experimental scopes with poor leave-one-cell-out predictability:

\[
w_{r,c}=\frac{r_{\mathrm{LOO-CV},r,c}^{-2}}{\sum_j r_{\mathrm{LOO-CV},r,j}^{-2}},
\qquad
M_{\mathrm{reliability}}=\sum_c w_{r,c}M_c.
\]

This is a sensitivity analysis, not a replacement of the primary score. Current-wise results remain available in full.

## 5. Whole-cell bootstrap classifier

Experimental bootstrap resampling is synchronized at the whole-cell level:

1. cells are resampled within condition and region;
2. the same sampled cell identities are used across all six currents in a replicate;
3. current-specific shrinkage LDA and QDA models are fitted;
4. source-level profile margins are aggregated across currents;
5. each simulated profile receives expected-region probability and a bootstrap margin interval.

This preserves the cell as the experimental unit without pretending that a stable 42-dimensional covariance can be estimated.

## 6. Operator hypotheses

### H0 — identical shared point

\[
O_{DH}=O_{VH}.
\]

This remains the strongest benchmark.

### H1 — common family and direction, phenotype-specific magnitude

For multiplicative coordinate \(k\),

\[
\log f_{r,k}=\lambda_r\log f_k^*,
\]

and for an additive coordinate,

\[
\Delta T_{50,r}=\lambda_r\Delta T_{50}^*.
\]

Here \(\lambda=0\) is identity and \(\lambda=1\) is the full endpoint. The prespecified ordered sensitivity is

\[
0\le \lambda_{VH}\le\lambda_{DH}\le1.
\]

No source-specific or current-specific magnitude is permitted.

Two H1 analyses are produced:

- an exploratory no-new-ODE search for approximately collinear DH/VH Sobol points in the same family;
- a stronger exact ray from identity to the saved Stage-3.2 preferred MFA point on all realized-Core sources.

### H2 — same family, independent phenotype points

DH and VH may use different points in one family. This is more flexible than H1 and must be interpreted with nested cross-validation.

### H3 — independent family and point

DH and VH may select different operator families and points. This is exploratory evidence for phenotype-specific effective mechanisms, not a shared operator.

## 7. Cross-validation for the exact MFA ray

### Leave one source out

For each held-out source, H0/H1 magnitudes are selected using all remaining sources, then frozen and evaluated on the held-out source.

### Leave one current out

For each held-out current, H0/H1 magnitudes are selected on the other five currents, then evaluated at the held-out current.

These procedures prohibit per-source and per-current tuning.

## 8. Exact Stage-3.2 MFA audit

The exact saved preferred MFA point is recovered from Stage-3.2 products. The expected family and approximate active coordinates are:

- `rhoAlpha_x_Pkgap_x_kappa`;
- \(f_{P_{K,\mathrm{gap}}}\approx0.1126\);
- \(f_{\rho_\alpha}\approx0.3007\);
- \(f_\kappa\approx0.2920\).

The default behavior is to stop if the exact saved point cannot be recovered. A documented approximate fallback requires an explicit command-line approval.

The exact point costs 20 sources × 6 currents = 120 perturbation simulations for the user's current panel.

## 9. MFA magnitude ray

The default grid contains 21 values:

\[
\lambda=0,0.05,\ldots,1.
\]

For 20 sources and six currents this costs

\[
21\times20\times6=2520
\]

perturbation simulations. The same phenotype-level \(\lambda\) applies to every source and every current within that phenotype.

## 10. Barium exact-zero diagnostic

The effective Kir factor is explicitly tested at

\[
0,10^{-6},10^{-5},10^{-4},10^{-3},10^{-2.5},10^{-2}.
\]

Exact zero is permitted because the factor is an effective reduced-model transformation, not a molecular blocker dose-response estimate. The diagnostic determines whether the response has saturated by \(10^{-3}\) or continues to improve at exact zero.

The test is direct CONTROL-to-BARIUM and remains diagnostic. The final causal combined-perturbation experiment must remain sequential:

\[
CONTROL\rightarrow MFA\rightarrow MFA+Ba,
\]

with MFA frozen before incremental Kir removal.

## 11. Prespecified heavy-search decision rule

No final heavy search is automatically approved by this overlay.

- If H0 is robust under strict, predictive, profile, bootstrap, LOSO, and LOCO criteria, retain one shared point architecture.
- If ordered H1 is robust and materially improves VH without sacrificing DH, freeze a common family/direction with two phenotype-level magnitudes.
- If only H2 succeeds, report a common effective family with phenotype-specific points and apply a flexibility penalty/nested CV.
- If only H3 succeeds, report phenotype-specific effective operator families; do not call the result a shared operator.
- If none succeeds, retain the negative result and do not enlarge flexibility post hoc.

## 12. Interpretation boundaries

- A large empirical LOO-CV radius denotes poor predictive concentration; it is not itself a direct measure of drug efficacy.
- Composite six-current log likelihood is a transparent score, not a formal likelihood under an estimated cross-current joint covariance.
- Biocytin spread supports syncytium-size differences but does not directly measure every junction's open probability.
- Operator factors are effective coordinates of a reduced model, not blocker dose-response constants.
- Final sources remain DH-like/VH-like forward-predictive model configurations until independently tested by Pipeline 2.
