# Evidence and status ledger

This ledger records the directly rechecked Stage-3.3.7 results behind the short logic report. No ODE simulations or statistical targets were refitted for this report. Earlier Stage-3 to 3.2 numerical conclusions are attributed to the uploaded integrated Results/Methods report rather than recomputed.

## Directly verified from the uploaded results archive

- Sources: 20; unique intrinsic hashes: 20; phenotype counts: {'DH': 12, 'VH': 8}.
- Frozen CONTROL source-current rows: 120; six-current profiles: 20.
- All 20 rows in sources_frozen.csv have Core, physical, gate-policy, mechanism-consistency and all-six structural flags.

## Full-panel MFA predictive H2 example

- candidate_id: 508fb6a7f7001ddcb86f6ea8
- dataset: pilot
- hypothesis: H2
- lane: predictive
- DH_n_sources: 12
- VH_n_sources: 8
- DH_predictive_ge6: 0.9166666666666666
- VH_predictive_ge6: 0.25
- DH_predictive_ge5: 1.0
- VH_predictive_ge5: 1.0
- peak_compatible: False
- peak_delta_DH: 0.0164986880708841
- peak_delta_VH: -0.0200641757452685
- peak_delta_DH_minus_VH: 0.0365628638161526

## Peak experimental targets

| contrast          | feature                | component         |   estimate |   bootstrap_ci_low |   bootstrap_ci_high |   bootstrap_sd | status    |   supported_sign |   n_valid_draws | units                   |
|:------------------|:-----------------------|:------------------|-----------:|-------------------:|--------------------:|---------------:|:----------|-----------------:|----------------:|:------------------------|
| CONTROL_to_MFA    | peak_depolarization_mV | delta_DH          |  1.1679    |           0.581786 |            1.85477  |       0.329478 | AVAILABLE |                1 |            2000 | feature_units_per_sweep |
| CONTROL_to_MFA    | peak_depolarization_mV | delta_VH          |  0.0462562 |          -0.44285  |            0.604301 |       0.268154 | AVAILABLE |                0 |            2000 | feature_units_per_sweep |
| CONTROL_to_MFA    | peak_depolarization_mV | delta_DH_minus_VH |  1.12164   |           0.328396 |            1.94994  |       0.417914 | AVAILABLE |                1 |            2000 | feature_units_per_sweep |
| CONTROL_to_BARIUM | peak_depolarization_mV | delta_DH          |  0.451268  |          -0.270174 |            1.16641  |       0.366917 | AVAILABLE |                0 |            2000 | feature_units_per_sweep |
| CONTROL_to_BARIUM | peak_depolarization_mV | delta_VH          | -0.864648  |          -1.30596  |           -0.42033  |       0.228345 | AVAILABLE |               -1 |            2000 | feature_units_per_sweep |
| CONTROL_to_BARIUM | peak_depolarization_mV | delta_DH_minus_VH |  1.31592   |           0.449975 |            2.17339  |       0.436092 | AVAILABLE |                1 |            2000 | feature_units_per_sweep |
| MFA_to_BARIUM     | peak_depolarization_mV | delta_DH          | -0.716628  |          -1.58261  |            0.137249 |       0.450885 | AVAILABLE |                0 |            2000 | feature_units_per_sweep |
| MFA_to_BARIUM     | peak_depolarization_mV | delta_VH          | -0.910904  |          -1.54479  |           -0.286453 |       0.323139 | AVAILABLE |               -1 |            2000 | feature_units_per_sweep |
| MFA_to_BARIUM     | peak_depolarization_mV | delta_DH_minus_VH |  0.194276  |          -0.934299 |            1.25628  |       0.555369 | AVAILABLE |                0 |            2000 | feature_units_per_sweep |

## Existing MFA sampled ranges (not continuous-space bounds)

- convergence: 24576 unique sampled points; DH max mean peak change = 0.0447901842533 mV/sweep; sources/region = {'DH': [4], 'VH': [4]}.
- pilot: 156 unique sampled points; DH max mean peak change = 0.0339898401698 mV/sweep; sources/region = {'DH': [12], 'VH': [8]}.
- mfa_ray: 21 unique sampled points; DH max mean peak change = 0.030862626794 mV/sweep; sources/region = {'DH': [12], 'VH': [8]}.

## Status boundaries

- Stage 3.3.8: latest execution workflow described in the preceding conversation. No new workstation reachability, heavy-screen, basin or sequential-barium results have been supplied.
- Targeted full-panel time-series replay: completion reported by the user. The new replay outputs are not in the Phase-11 archive audited here.
- Age restriction: exploratory; older DH-CONTROL filenames 4_DH_1 and 4_DH_2 were inferred in the earlier discussion and require laboratory confirmation. No all-feature q-values from the corrected/retracted prose are repeated here.
- Quotas, independent holdout designs and classifier specificity requirements described in older snapshots have been superseded by subsequent project decisions.

## Source file hashes

- `sources_frozen.csv`: `ca2a719706be124b801252c74d9e275187b496741d99861267f1569afaabed37`
- `baseline_canonical.csv.gz`: `c8d38b81bad62148c9652646b386ced90125dbe30ca5ed8a8c02f7088aeed2d7`
- `hypothesis_summary.csv`: `3a48cc1e048405dd75bf6405cafc8bdcdd5d29934649ae27db63f32214f55341`
- `experimental_signature_targets.csv`: `3249548572b287b676b54a5d25243529ebd8960430963bcba2c117d2564f85f1`
- `convergence_point_regions.csv.gz`: `e198462986535117e4429d3acbfa196fc68a0456f27ffe52d4411a322f0bc8f2`
- `pilot_point_regions.csv.gz`: `53ee505712633c56f7c0137b6c7ff2661de7a3ba66e4a22451d3d0dd8d9f11fe`
- `mfa_ray_point_regions.csv.gz`: `40b0912c727693f0c86e60dac797439442a7d489a0e2390eef29737dbef2b8e4`
- `review_gate.json`: `dda9d1d3c44f2f01c9ac3d2e078e227d0e48ef6f47a608ab84cfac6efcf91403`
