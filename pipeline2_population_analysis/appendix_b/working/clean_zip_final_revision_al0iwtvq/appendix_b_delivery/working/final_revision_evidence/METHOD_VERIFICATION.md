# Final Appendix B methods verification

2026-10-20. Read-only inspection of accepted frozen source; no recordings opened, no features fitted, and no analysis or resampling executed. The only outputs of this inspection are this note and its source-hash inventory.

## Source identity

Throughout this note `SNAP/` means:

`releases/PIPELINE2_R9_NUMERICAL_RELEASE_20261018/reproducibility/original_provenance/source_final_snapshot/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/`.

`local_trace.py`, `pipeline.py`, `metric_eligibility.py` and `population_reference_r9.py` have exactly the hashes recorded for the executed final analysis in `reproducibility/original_provenance/21_final_full_advanced_analysis_source_sha256.json`. Exact hashes are in `METHOD_SOURCE_HASHES.json` beside this note.

The accepted figure exporter at `extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_report_repair_20261018T215959Z/waveforms_parts/part3/executed_sources/processed_waveform_report_repair.py:70–147` captures the actual arrays from the same `pipeline.feature_row` / `local_trace.analyze_k_trace` producer. Its copies of `pipeline.py` and `local_trace.py` are byte-identical to `SNAP/`. Figure baseline and drift processing are therefore the metric processing, rather than a separate plotting baseline. The exporter records zero historical-smoothing reapplications (`:140–144`).

## Baseline and drift correction

- `SNAP/pipeline.py:312–319`: the baseline interval is `[max(0,onset−20), max(baseline_start+1,onset−1)]` seconds on the acquisition time axis. For the normal 30-s onset this is 10–29 s in the recording, i.e. −20 through −1 s relative to onset. The exact formula should be retained in the author map; ordinary prose can say “−20 to −1 s before onset (with the recording-start boundary respected).”
- `SNAP/local_trace.py:1348–1352`: interval endpoints inclusive; at least 20 baseline samples required. Deglitching uses the existing 0.21-s Hampel filter at 5 noise scales, before baseline estimation.
- `:283–301`: robust line estimated by least squares with iterative rejection of residuals exceeding 3.5 robust scales, up to six iterations, retaining at least three fit samples.
- `:1353–1362`: baseline noise for the drift decision is `sigma_raw = 1.4826 median(|r−median(r)|)`, where `r` are the baseline residuals from that line on the deglitched signal. If unavailable/nonpositive, sample SD is used. A line is subtracted from the entire signal only when `|slope| × max(baseline_end−baseline_start,medianΔt) > 2 × max(sigma_raw,EPS)`. The baseline median of the resulting signal is then subtracted. The inequality is strict “greater than,” not greater than or equal to.
- `:1363–1366`: existing denoising follows baseline correction. Previously recorded historical smoothing is not repeated; the existing analysis filter remains part of the accepted feature procedure.
- `:1542–1546,1571`: despite its field name `RawSNR`, the actual common SNR is peak amplitude divided by `1.4826 MAD` of the **filtered** baseline. If that denominator is invalid or ≤EPS, the prefilter baseline-residual estimate, bounded below by EPS, is substituted. The common metric admission threshold is SNR≥5 (`metric_eligibility.py:85–88`). Do not call the denominator raw ADC noise.

Suggested compact prose:

> Baseline correction uses the interval −20 to −1 s before stimulation. A robust linear trend is removed only when its predicted change over that interval exceeds twice the baseline residual-noise estimate; the corrected baseline median is then subtracted. Noise smoothing is a separate operation, and previously recorded smoothing is not repeated.

Suggested brief footnote:

> The baseline is clipped to the recording start when required. Residual noise is 1.4826 times the median absolute deviation, with sample-SD fallback. All admitted metrics require peak-to-filtered-baseline-noise ratio ≥5.

## Direct recovery versus exponential decay fit

Direct recovery (`SNAP/pipeline.py:298–309,339,351`):

- Takes the decreasing isotonic postpeak envelope supplied by `analyze_k_trace`, finds the observed A/e crossing, and subtracts peak time.
- Requires a positive peak, at least three envelope samples, a finite crossing strictly later than the peak. Inverse interpolation has no extrapolation (`local_trace.py:1250–1274`).
- The decay envelope ends at the first return within `max(2 sigma_filtered,0.05A)` sustained for 0.10 s, if that is more than three samples after the peak; otherwise it extends to the recording endpoint (`:1381–1390`). Direct t1/e does not require a complete return to zero and does not substitute fitted tau for an absent crossing.
- Common successful-extraction/source/manual-exclusion/SNR checks plus positive in-recording peak and observed finite crossing are the eligibility requirements (`metric_eligibility.py:85–93,120,133`).

Tau fit (`SNAP/local_trace.py:1277–1324`):

- Fits `a exp(−x/tau)+c` to the processed signal, not the decreasing isotonic envelope.
- The ordinary segment starts at the first postpeak sample ≤0.90A and ends at the first subsequent sample ≤0.10A; absent high/low landmarks fall back respectively to the peak / recording end. If the segment spans fewer than eight sample intervals, its endpoint is extended to the first nonpositive response, otherwise to the earlier of recording end and 3000 samples after fit start.
- Fits only finite x,y with `y>−0.25A`; requires ≥8 remaining points.
- Bounded robust least squares, `soft_l1`, at most 5000 evaluations: `0.1A≤a≤2.5A`, `−0.3A≤c≤0.3A`, `max(medianΔt/2,EPS)≤tau≤max(20×segment_duration,1 s)`. No extra rejection solely because a parameter is on a bound.
- Common validity checks, converged optimizer, positive tau, R²≥0.80, ≥8 points, `peak_time≤fit_start<fit_end≤trace_end`, and absence of `TAU_FIT_FAILED` / `TAU_POOR_FIT` are the actual metric admission checks (`metric_eligibility.py:113–119,134`). There is no additional RMSE threshold.

Suggested concise description/footnote:

> Direct t1/e requires an observed A/e crossing of the decreasing postpeak envelope. Decay tau is fitted separately by a bounded robust monoexponential plus offset, normally over the observed 90–10% segment, with the recording endpoint or the existing short-segment fallback used when necessary. Admission requires convergence, at least eight finite fit points, positive tau, R²≥0.80 and a valid postpeak fit window.

If space is tight, put the segment selection and fit gates in one footnote. Avoid saying every tau was fitted strictly between observed90% and10% crossings; the accepted implementation contains explicit fallbacks.

## Matched-Control regression and Eq. B.5

`SNAP/population_reference_r9.py` is the final executed reference implementation, hash `9129207ac42375ae0fecc327de44468e218ee3e988de336e8810fbb7b12e2172`.

- `:108–127`: eligible peak and direct t1/e must be finite, positive and calculated from the identical technical-repeat intersection. Natural logarithms are used.
- `:31–32,177–211`: exact domain × ZT × region × protocol matching; no pooling over regions, protocols or ZTs.
- `:132–153`: OLS with intercept: `log(t1/e,j)=alpha+beta log(Aj)+epsilon_j`. At least three distinct training Control animals and a nonzero log-amplitude range are required. This is an observed baseline-relative response amplitude, not stimulus strength or known physical release.
- `:215–235`: every point fit omits one Control animal, retaining NControl−1 animals.
- `:237–273`: a Control target uses the fit omitting itself. A Pilocarpine target uses the arithmetic mean of predictions from all Control animal-out fits. Its point prediction is thus `mean_l[alpha_(−l)+beta_(−l) log(Ai)]`. Every required point fit must be estimated and contain target logA within its observed training range; otherwise extrapolated values are diagnostic-only, not admitted scores.
- The admitted prediction is exactly `ReferencePredictedLogT1e`, the hatted prediction in Eq.B.5; residual is prediction minus observed logt, hence positive means faster than predicted (`:271–275`). No exponentiation is needed before forming e.
- `:184–192,215–223,277–305`: 20,000 animal-resampling draws share source animal counts over regions and protocols within ZT. Refit omits every clone of the target/omitted source animal; repeated bootstrap copies do not become new independent training animals. Bootstrap OLS requires at least three unique retained source animals (`:156–173`).
- `:277–305,372–431`: intervals propagate reference refits and shared target-animal sampling, conditional on measured target features and successful refits. They do not include unestablished physical conversion or technical feature uncertainty. No reference P values are calculated. With fewer than two eligible target animals, a finite point estimate can be shown but a population interval is withheld. Report valid draw fraction where relevant.
- `:45–54` explicitly qualifies between-session scale comparability for the historical response scale. Amplitude conditioning cannot itself establish that equal numerical amplitudes represent equal physical potassium burden.

Suggested compact text, maintaining Eq.B.5 numbering by using an unnumbered regression display:

> Within each ZT×region×protocol, matched Control animals supply the ordinary least-squares relationship `log(t1/e)=alpha+beta log(A)+epsilon`, using joint valid peak and recovery measurements. The prediction from this relationship is the hatted term in Eq.B.5. Control targets are excluded from their own fits; Pilocarpine predictions average the Control animal-out fits. Each fit requires at least three training animals and target amplitude within its training range. Animal resampling refits the reference as well as resampling targets; intervals remain conditional on measured target features and successful refits. Interpretation at matched amplitude also remains conditional on comparability of the reconstructed response scale across recordings.

## Wording safeguards for root revision

- Replace “no test is added” with “Reference comparisons are reported with uncertainty intervals rather than P values.” This is an explicit methodological fact, not a new decision.
- Replace “finite score without an identifiable population interval” with “A score based on a single eligible animal can be reported, but it cannot establish uncertainty between animals.” For a more general statement, “Some subsets support a numerical score but contain too few animals for a population interval.”
- Shared descriptor inputs mathematically/statistically induce dependence; add a sentence that descriptors must not all be used as independent constraints. No covariance estimation or new analysis is requested.

