# K_BUFFERING_FULL_DATASET_CLARIFIED_V2

Version: `2026-09-02-source-reconciled-v2`

This is a reviewed upgrade layer for the existing `K_BUFFERING_FULL_DATASET_PIPELINE`. It does not discard the validated PXP extractor/statistics. It adds a frozen cohort ledger, DAT-first raw physiology, historical calibration recovery, controlled source fallback, revised smoothing/zeroing QC, and primary robustness based on the four non-100-Hz K protocols.

## Frozen scientific rules

- Biological replicate: animal/date folder.
- One valid trial is sufficient for an animal–protocol value.
- Two trials are used to estimate technical repeatability, not to double biological N.
- Primary K protocols: `2.5Hz_40s`, `5Hz_20s`, `10Hz_10s`, `10Hz_30s`.
- Primary robustness: at least 3 of those 4 protocols.
- 100 Hz: excluded from primary K/robustness; retained for LFP-conditioning or separate sensitivity.
- Primary raw waveform: DAT when identifiable and usable; PXP raw is fallback.
- ABF: inventoried as continuous experimental/calibration evidence; it is not silently substituted because event alignment must be verified from tags/LFP.
- Calibration: exact PXP history/stored K validation, then RLT, then tagged calibration ABF reconstruction.
- Drift: robust pre-stimulus zeroing and robust linear detrending when baseline drift exceeds noise.
- Oscillation labels: noise annotation, not blanket exclusion; standard processing is compared against an Igor-style binomial-100 sensitivity.
- Barium: primary analysis uses pre-barium standard protocols only.

## Final cohort

| Condition | ZT3 | ZT8 | ZT15 |
|---|---:|---:|---:|
| Control | 7 | 8 | 6 |
| Pilocarpine | 6 | 9 | 10 |

Total primary animals/date folders: **46**.

Control ZT3 `250401` is retained in the audit ledger but excluded from the primary cohort. Added `240430` and `240502` are included.

## Use

The package expects the earlier pipeline to remain installed because its `bin/kbuffer` command supplies the validated PXP scan/extract/analyze stages.

```bash
./run_clarified_full_dataset.sh \
  --base-pipeline "/path/to/K_BUFFERING_FULL_DATASET_PIPELINE" \
  --data-root "/path/to/Kabeer_data" \
  --run-root "/path/to/runs/full_dataset_clarified_v2" \
  --bootstrap 20000 \
  --seed 20260902
```

The runner stops before final statistics if the source/calibration/smoothing gates fail.

See:

- `docs/RUNBOOK_CLARIFIED_V2.md`
- `docs/FINAL_AMBIGUITY_AUDIT.md`
- `docs/METHODS_AND_SOURCE_POLICY.md`
- `config/K_BUFFERING_FINAL_CLARIFIED_DATA_LEDGER.xlsx`
