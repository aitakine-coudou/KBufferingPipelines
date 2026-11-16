# Numerical and reporting verification

## New analysis scope

The four retained intrinsic model implementations and the copied archived model code are unchanged. No manuscript file, upstream acceptance result, model label, or pharmacological selection was edited.

The reported new numerical set contains 504 trajectories: 424 main protocol runs, 48 separately prescribed-source runs, 20 cumulative long-time runs, and 12 intermediate continuous-source checks. Twelve additional replays evaluate solver/sampling and literal cumulative-coordinate consistency. Preceding-audit results are reused and labelled separately.

## Automated tests

`python -m pytest -q tests` completed with **19 passed**, including after extraction of the compact analysis ZIP into an independent directory.

Tests cover source hashes; frozen intrinsic parameters; protocol counts; event and missingness handling; cumulative/generic comparisons; finite-time recruitment bounds; exact EF arithmetic; equal prescribed input dose; source-timing dependence; original G-coordinate replay; independent Radau checks; signed mass balances; stationary spectra; baseline drift; reservoir versus local contributions; a synthetic crossing-time example; and the intermediate continuous-source scope.

These tests verify the declared calculations. They do not estimate neuronal release, confirm population fit, establish anatomical parameter values, or validate the unknown original population feature extractor.

## Numerical checks

The summary `outputs/new_numerical_checks.csv` contains 39 numerical/algebraic verification records. Checked Radau/tighter-sampling extracellular-potassium discrepancies are below 3.7e-7 mM, and checked crossing-interval changes are below 0.02 s. Four literal original-G replays differ by less than 2e-7 mM. The algebraic physical-coordinate and prescribed-source identities are checked separately.

The source, state, and screening-unit conventions are stated in the report. Numerical concentration/voltage bounds are inherited model-domain screens, not experimental viability thresholds.

## Report and figure QA

The report has **14 pages**; the main figure PDF has **3 pages**; the supplementary figure PDF has **4 pages**. Each component chart is a separate Matplotlib figure; composite PDFs retain vector plotting elements. All report pages were rendered to images and inspected in contact sheets, with detailed Methods, tables, figures, and reference pages checked at full resolution.

The report was rebuilt from a clean extraction of the compact bundle. Final pdfLaTeX logs contain no warnings, undefined references, missing glyphs, overfull boxes or underfull boxes. The source manifests and figure manifest are supplied.

## Completion boundary

The handoff does not provide a complete duration catalogue, numerical animal reference tables, source waveform, source amplitude calibration, or original extractor/QC implementation. The published 30-s train anchors a timing-matched input experiment; the selected exchange values and source envelopes remain model hypotheses. All missing crossings remain missing, and sustained adaptation is distinguished from post-input recovery.
