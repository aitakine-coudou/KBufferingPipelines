# Potassium dynamics: model versions, timing and input

## Read first

`K_Dynamics_Timing_Input_Report.pdf` contains the analysis and all main/supplementary figures.
`K_Dynamics_Main_Figures.pdf` contains three figure pages; `K_Dynamics_Supplementary_Figures.pdf` contains four.

This is a standalone addition to the existing analysis. It does not alter `mock_article.tex`, upstream acceptance, intrinsic parameters, model labels, or pharmacological selection. The copied `reference_code/astrodeg/model.py` is unchanged.

## Experimental basis and unresolved mapping

The newly supplied population handoff specifies metrics, data hierarchy and output-table names, but **no numerical stimulus durations**. The already supplied Kiani/Kabeer paper, Methods 2.3, specifies **10 Hz for 30 s** for the published K-transient analysis; other tested frequencies range from 2.5 to 100 Hz. The complete protocol/duration catalogue of the population pipeline remains **[TO VERIFY]**.

The new timing experiment represents a **30-s input envelope**, not an explicit 300-pulse neuronal simulation. Its source amplitudes and temporal envelopes are declared model-input hypotheses, not inferred neuronal potassium release. Twenty seconds of preparation and 150 seconds after source offset are analysis choices. The source waveform, baseline and extracellular exchange need calibration before claiming a quantitative population match.

## Fixed model inventory

D1, D2, D3 and V1 are the same retained intrinsic implementations from the supplied manuscript/audit. These are three DH-like and one VH-like model implementation, not biological replicates or four independent estimates of regional prevalence.

No intrinsic conductance, recruitment threshold/slope, conversion factor, volume, model clock or initial hidden allocation was refitted. Only specified external source/exchange settings and the named memory option change.

## Completed experiments

- 424 protocol runs: 240 finite reservoir pulses, 120 sustained-window comparisons, 48 no-load controls, and 16 equal-dose shaped inputs.
- 48 prescribed-source runs separating potassium release from basal exchange.
- 20 new cumulative long-time runs completing all five weak-supply bath levels.
- 12 intermediate-exchange uninterrupted 600-s runs.
- 12 additional trajectory replays for solver/sampling and literal G-coordinate verification.

The first four categories total **504 reported model trajectories**. They are not an experimental sample size. The preceding audit's archived generic trajectories and roots are reused and explicitly labelled.

The original cumulative model is lambda=0. The compensated generic versions use memory times 300 and 7200 s. An exact physical-coordinate rearrangement is used for stable computation; literal original G-coordinate replays verify it. All native integration times are milliseconds. Display seconds are exact unit conversion, not rescaled dynamics.

## Key files

- `PROTOCOL.json`: declared input grid, timing, units and scope.
- `sources/terminal_model_inventory.csv`, `terminal_intrinsic_parameters.csv`, `model_cells.csv`: unchanged model/source records.
- `outputs/protocol_comparison_metrics.csv`: all 424 protocol rows, including undefined/censored metrics and no-load controls.
- `outputs/cumulative_generic_differences.csv`: exact matched-record comparisons.
- `outputs/cumulative_sustained_all_loads.csv`: all 20 new cumulative sustained results.
- `outputs/sustained_cumulative_generic_all_loads.csv`: joined cumulative/generic endpoints with drift and gating records.
- `outputs/intermediate_sustained_600s.csv`: the twelve intermediate continuous-input results.
- `outputs/stationary_physical_timescales.csv`: verified stationary physical modes versus the memory mode.
- `outputs/recruitment_prerequisites.csv`: actual gate thresholds and a finite-time loading bound.
- `outputs/prescribed_source_metrics.csv`: all 48 separate source/sink pulse outcomes.
- `outputs/post_off_flux_budgets.csv`: signed reservoir and membrane contributions during the 75–25% decline.
- `outputs/matched_no_load_effect_metrics.csv`: counterfactual diagnostic, not a replacement for raw baseline-referenced metrics.
- `outputs/model_scaling_descriptive.csv`: descriptive model input-grid slopes. No animal inference or healthy-reference resilience is estimated.
- `outputs/model_metric_handoff.csv`: finite-pulse model features with units/scope/validity columns. Exact matching to the population extractor remains **[TO VERIFY]**.
- `outputs/new_numerical_checks.csv`: 39 numerical/algebraic check records.
- `figures/figure_manifest.json`: figure and component-file provenance.
- `SOURCE_MANIFEST.csv`: copied-source hashes.

## Metric conventions and boundaries

`analysis/metrics.py` explicitly defines the model counterpart:
- baseline = final five seconds before input;
- positive peak across the specified observation;
- linear interpolation for 25/75% crossings;
- missing crossing stays missing;
- `t1e_from_peak_s` is a crossing measure;
- fixed-window AUC and baseline-referenced undershoot;
- `tau_logfit_75_25_s` is a declared fixed-baseline log-linear diagnostic, **not** the unprovided original experimental tau routine;
- a numerical amplitude floor of 1e-4 mM is not an experimental detection threshold.

Original experimental smoothing, fit interval, crossing QC and healthy reference are not reconstructed from the handoff alone. The model K signal belongs first in the concentration domain (`ExactHistoricalK`), not the K-electrode voltage domain or the astrocyte membrane-voltage domain.

EF is available only when both intervals exist. Adaptation toward a new plateau under a still-positive source is not silently labelled post-stimulus clearance. Input frequency, duration, source rate, total prescribed dose and resulting peak concentration are different load variables.

## Rebuild

For figure/report reproduction from the included saved data:

```bash
python analysis/plot_protocol_comparison.py
python analysis/build_report.py
python -m pytest -q tests
```

For the full declared numerical analysis (new output only, not a manuscript overlay):

```bash
python analysis/run_protocol_comparison.py
python analysis/complete_cumulative_audit.py
python analysis/intermediate_sustained.py
python analysis/source_pulse.py
python analysis/postprocess_protocols.py
python analysis/dynamical_conditions.py
python analysis/validate_numerics.py
python analysis/export_handoff.py
python analysis/plot_protocol_comparison.py
python analysis/build_report.py
python -m pytest -q tests
```

The report needs pdfLaTeX and the packages stated in `Report.tex`. Python dependencies are recorded in `environment.json`; the plotting environment is separately recorded under `figures/`. Long-time outputs remain a mechanistic appendix. Do not change their axes to make an hours-scale trajectory look like a seconds-scale one.

## Archive editions

The main analysis bundle retains all summary rows and the saved trajectories required by its figures, along with reproducible drivers and unchanged model inputs. A separate full-trajectory archive contains every newly reported time-series CSV. Drivers check both cache metadata and trace-file existence, so omitted unplotted traces can be regenerated safely.

## Required data for the next population comparison

Supply the actual stimulus/timebase manifest, the primary animal-phenotype and healthy-reference tables named in the handoff, the feature-extraction code/QC settings, calibrated example traces, and the proposed source/observation mapping. A prescribed time-dependent release can be used without implementing a neuronal network. The full coupled neuron–glia model is needed for feedback/excitability questions, not for computing waveform metrics.
