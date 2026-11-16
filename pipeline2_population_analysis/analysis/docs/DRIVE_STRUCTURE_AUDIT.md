# Google Drive structure audit — Kabeer full Data

Audit date: 2026-08-21

## Root structure

The Drive root is named `Kabeer full Data` and contains two biological-condition trees:

```text
Kabeer full Data/
├── Control Experiment/
│   ├── ZT3/
│   ├── ZT8/
│   └── ZT15/
└── Epileptic Experiment/
    ├── ZT3/
    ├── ZT8/
    └── ZT15/
```

The local runner expects this structure. The path supplied with `--data-root` must point to the directory **containing** `Control Experiment` and `Epileptic Experiment`.

## Date-folder inventory

| Condition | ZT | six-digit animal folders | count |
|---|---:|---|---:|
| Control | 3 | 230925, 230926, 231002, 231003, 231010, 250401 | 6 |
| Control | 8 | 240205, 240206, 240213, 240214, 240220, 240228, 240312, 250204 | 8 |
| Control | 15 | 240222, 240226, 240227, 240325, 240326, 240411 | 6 |
| Epileptic | 3 | 240319, 240321, 240403, 240418, 240516, 250127 | 6 |
| Epileptic | 8 | 240404, 240514, 240515, 250128, 250219, 250327, 250415, 250505, 250506 | 9 |
| Epileptic | 15 | 250121, 250122, 250211, 250226, 250402, 250403, 250422, 250424, 250429, 250430 | 10 |

Total candidate animal folders: **45**.

The pipeline does not impose `n=6`. It reports the actual sample size in every cell and handles unbalanced/missing regions. Biological inclusion is controlled explicitly by `cohort_manifest.csv`.

## Non-animal folders excluded automatically

Only direct child folders whose names are exactly six digits are treated as animal/date folders. This automatically excludes examples observed in Drive:

- `231019_Taining`
- `231009_SLE`
- `250225_Calibration`
- image/video folders
- temporary and lock files

## Per-date contents observed

Most date folders contain the following layers:

```text
YYMMDD/
├── <date>...Experiment.pxp        # primary analysis source
├── slice...DHC.dat                # PatchMaster audit/fallback
├── slice...VHC.dat                # may be absent
├── Notebook_*.docx                # experimental/QC metadata
├── *.abf                          # continuous acquisition and/or calibration audit
└── *.rlt                          # Clampfit calibration provenance, where present
```

The PXP is the primary source because it generally contains raw K-electrode waves, the historically calibrated K waves, protocol labels, and Igor processing history. DAT and ABF are retained for validation and fallback rather than being required for every primary feature calculation.

## Variants the runner must handle

The Drive audit identified these non-uniform cases:

1. **Nested raw waves.** Some PXPs place raw voltage waves in `root:OLD WAVES`, while calibrated waves remain in `root`. The new extractor traverses all Igor data folders.
2. **Different folder names for LFP.** Both `LFP` and `LFPs` occur. LFP is not required for the primary PXP feature extraction.
3. **Wave-name variants.** Examples include `10Hz30`/`10Hz30s` and `2_5Hz40`/`2.5Hz40s`. Names are canonicalized.
4. **Multiple PXP candidates.** Control ZT8 `240213` contains `240213_Experiment.pxp`, a copy, and `Redo_Experiment_13.pxp`. The confirmatory pipeline stops and requires a `PXPOverride`; it does not guess between scientifically distinct candidates.
5. **Missing regions.** Pilo ZT3 `240516` lacks DH; pilo ZT8 `250128` was observed with DH only. Marginal regional summaries retain the available region, while paired DH–VH contrasts exclude incomplete animals automatically.
6. **Date mismatch in filename.** Pilo ZT15 folder `250402` contains `250401_ZT15_Pilo_Experiment.pxp`. The animal/date identity comes from the folder and manifest; the original PXP filename is preserved in the audit.
7. **Duplicate DAT variants.** For example, pilo ZT15 `250122` contains original/latest DAT variants. This does not create duplicate animals because PXP is primary.
8. **Known ZT3 timing/QC exception.** Control `230925` uses an earlier stimulation window; its primary VH response is excluded by the supplied manual-QC configuration because of documented sensor oscillation.

## Ledger cross-check

The six experiment workbooks were inspected. Their protocol sheets largely reproduce the date-folder inventory. Two discrepancies must remain visible rather than silently reconciled:

- Control ZT3 ledger includes `240430` and `240502` but not the Drive date folder `250401`.
- Control ZT8 ledger contains apparent invalid/typographical date values `242020` and `242028` in addition to the actual folder dates.

For the computational run, the local six-digit folders plus the reviewed cohort manifest are the source of animal identity. The ledgers are supporting audit material, not an automatic inclusion authority.

## Pipeline readiness conclusion

The earlier ZT3 scripts were not suitable for this tree without modification because they hard-coded ZT3 dates, PXP paths, calibration equations, and output directories. The full-dataset runner supplied here removes those assumptions and adds:

- recursive six-cell discovery;
- manifest-controlled inclusion;
- ambiguity blocking for multiple PXPs;
- nested-wave extraction;
- stored historical K-wave use;
- missing-region support;
- per-animal caching/resume;
- separate voltage and exact-K inference;
- per-ZT and cross-ZT small-N statistics using animals as biological replicates.
