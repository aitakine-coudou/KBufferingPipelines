# Full-dataset pipeline validation

Validation date: 2026-08-21

## Static validation

- All package modules pass `python -m compileall -q src`.
- Both shell launchers pass `bash -n`.
- Five unit tests pass:
  - raw PXP wave-name canonicalization;
  - historical-K wave-name canonicalization;
  - exclusion of fit/average waves;
  - exact-six-digit animal discovery plus notebook QC flagging;
  - ambiguity detection when multiple non-copy PXPs are present.
- The cross-ZT model uses the animal-level paired DH–VH contrast as its primary response. The original row-level `Condition × Region × ZT` model remains a sensitivity analysis.

## Representative two-domain PXP smoke test

The generalized extractor was run end to end on:

- Control ZT8 `240213_Experiment.pxp`, where raw voltage waves are nested under `root:OLD WAVES`, calibrated waves are at root, and LFP waves are nested separately.
- Pilocarpine `240319_Pilo_Experiment.pxp`, containing historical exponential calibration and both regions.

The smoke run produced:

- 80 trial-domain rows;
- 40 animal–region–protocol rows;
- both `VoltagePXP` and `ExactHistoricalK` domains;
- no failed animal extractions;
- successful statistical runs in both domains;
- successful calibration-sensitivity matching for 20 protocol rows, 4 primary rows, and 4 robustness rows.

## Regression validation against the established ZT3 extractor

For all 20 standard historical-K traces of pilo animal `240319`, the generalized extractor was compared with the prior ZT3 PXP extractor. Maximum absolute and relative differences were exactly zero for:

- peak amplitude;
- 25–75% rise time;
- 75–25% decay time;
- EF accumulation/clearance ratio;
- direct t1/e;
- fitted tau.

The metric-by-metric audit is stored in `REGRESSION_VALIDATION_240319.csv`.

## Missing-region validation

The generalized extractor was separately run on pilo ZT8 `250128`, which contains DH but no VH. It produced:

- 20 trial rows;
- 10 protocol-domain rows;
- all five standard protocols;
- both voltage and exact-K domains;
- DH only;
- no extraction failure.

This confirms that a missing region is retained for marginal summaries and does not cause the animal-level extraction to fail. Such an animal is automatically absent from paired DH–VH contrasts.

## Small-N behavior

The statistical stage was smoke-tested with one animal per condition. It completed without treating missing groups or technical repeats as extra biological animals. The full analysis reports cell-specific sample sizes and leaves non-estimable effects explicitly missing rather than fabricating balance.

## Drive inspection boundary

The Google Drive hierarchy, all six condition/ZT containers, all 45 direct six-digit date folders, the six experiment ledgers, and representative per-date file layouts were inspected. Several PXP files exceed the connector's 256 MiB raw-download limit, so every full PXP could not be parsed remotely. The local `scan` and `extract` stages are therefore mandatory final checks on the user's complete local copy.

## Remaining confirmatory review gates

The software is ready for a complete local run, but final confirmatory results still require human review of:

1. `cohort_manifest.csv` biological inclusion;
2. any `AMBIGUOUS_MULTIPLE_PXP` selection, especially Control ZT8 `240213`;
3. notebook-derived manual exclusions beyond the supplied `230925` rule;
4. extraction failures, duplicate-wave audits, and PXP parse errors;
5. exact-K availability and provenance per animal;
6. the ledger/folder discrepancies documented in `DRIVE_STRUCTURE_AUDIT.md`.
