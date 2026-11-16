# 250424 VH low-frequency release review

No independently verified primary correction is supported. The original PXP was reread and its byte hash and all four selected low-frequency voltage hashes agree with R9. The actual history contains their imports/renames and several2.5-Hz background subtractions, but no5-Hz/2.5-Hz VH sensor-calibration assignment or stored calibrated output. Existing four10-Hz outputs and all eight valid voltage identities remain available.

The K2 expression documented at the10-Hz assignments does not identify the missing low-frequency input reference. The5-Hz candidate is preserved outside primary ingress. Actual fixed-offset invariance comparisons were independently rechecked; conditional passes cannot establish its absent historical input state, and strict failures remain failures. No concentration, gain or filter was fitted to Excel or tissue peaks.

The archived `MATCHED_FIXED_UNIT_GAIN` label describes a diagnostic method, not waveform-transfer validation. Its actual correlations/errors and the separate native-filter residuals do not satisfy the established full-waveform reconstruction contract. The release reports them as diagnostics, without promoting their label into a verification flag.

All four missing historical primary trial states remain explicit NA. No downstream numerical result is changed. A preserved correctly referenced K output or an explicit acquisition processing/reference record for these low-frequency inputs is the specific evidence needed; a universal RLT decoder or another full pipeline run is unnecessary.
