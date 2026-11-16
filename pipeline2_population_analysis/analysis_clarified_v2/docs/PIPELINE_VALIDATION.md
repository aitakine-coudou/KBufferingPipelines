# Pipeline validation

## Static validation

- All Python modules compile with `python -m compileall`.
- Shell runner passes `bash -n`.
- Six unit tests pass:
  - polynomial calibration parsing;
  - exponential calibration parsing;
  - one-trial aggregation;
  - three-protocol robustness eligibility;
  - 100-Hz primary exclusion;
  - final cohort count/exclusion rules.

## Representative DAT validation

The DAT extractor was tested against the supplied Control ZT3 `231010` PatchMaster files and notebook. It recovered both DH and VH for all four primary protocols and both technical trials. It correctly used protocol-labelled series rather than assuming notebook and HEKA series numbers were identical; this is necessary because the notebook series numbers can be shifted by continuous/single records.

## Representative calibration validation

The calibration-provenance parser was tested on `231003_Experiment.pxp` and recovered the exact historical polynomial:

```text
K = 3.56 + 4.0312*V + 85.06*V^2
```

The DAT-calibration stage then transformed all 16 primary non-100-Hz DAT trials into concentration space and generated valid kinetic features.

## Reconciliation smoke test

For the representative `231003` animal:

- DAT was selected as raw physiology.
- DAT plus the exact historical PXP equation was selected as calibrated physiology.
- Both domains produced four animal-region protocols.
- One-trial aggregation is supported, while the test animal retained two trials.
- 100 Hz was absent from primary analysis input.

## Full local validation still required

Large Drive files are intentionally processed on the user's local computer. The final runner stops unless:

- all 46 included animals are present;
- all reviewed PXP overrides resolve;
- the two added control ZT3 dates extract;
- 240515 and 250424 calibration fallbacks resolve;
- smoothing sensitivity passes for the three noise-labelled dates;
- every expected animal-region has 10-Hz/30-s;
- every robustness estimate has at least three non-100-Hz protocols.
