# Methods and source-reconciliation policy

## Source roles

The raw electrophysiological signal and the historical calibration are separate evidence streams.

### Raw physiology

1. **DAT** — preferred automatic source because PatchMaster preserves protocol series and channels.
2. **Experimental ABF** — continuous raw cross-check/fallback. It is inventoried automatically, but substitution requires event alignment from tags/LFP.
3. **PXP raw wave** — fallback when acquisition files cannot provide the selected trace.

### Calibration

1. **PXP history / stored calibrated K wave** — recovers the actual historical equation, zeroing, and processing provenance.
2. **RLT** — recovers the Clampfit fit family and coefficients.
3. **Tagged calibration ABF** — reconstructs the calibration when exact fit parameters are not preserved.
4. **Raw voltage only** — retained when no reliable calibration exists; absolute mM and mM/s claims are omitted.

The legacy output domains remain named `VoltagePXP` and `ExactHistoricalK` so the existing statistics command continues to work. New columns make the actual source explicit. Scientifically, interpret them as:

- `RawVoltage_Reconciled`
- `HistoricalCalibratedK_Reconciled`

`ExactHistoricalK` means exact historical *processing provenance*, not error-free ground-truth extracellular concentration.

## One-trial rule

For animal `i`, region `r`, protocol `p`, a valid animal-protocol estimate exists when at least one trial passes QC. Two trials permit estimation of technical variance. They never create two biological observations.

## Robustness

Primary robustness is:

\[
\left|\frac{d\log EF}{d\log(\mathrm{relative\ K\ peak})}\right|,
\]

using only:

- 2.5 Hz / 40 s
- 5 Hz / 20 s
- 10 Hz / 10 s
- 10 Hz / 30 s

A minimum of three distinct protocol points is required. The enhanced output records protocol count/list, R², and leave-one-protocol-out slope ranges when four points are available.

## Noise and smoothing

The primary DAT processing retains Hampel filtering, short median prefiltering, and the validated low-pass trajectory. For notebook-labelled oscillation/noise dates (`230925`, `250505`, `250506`), the pipeline also computes an Igor-style binomial-100 sensitivity. It does not exclude the animal merely because oscillation was written in the notebook. It stops only when peak/EF/rise/decay landmarks remain materially method-dependent.

## Drift and zeroing

Raw DAT/ABF signals use a robust pre-stimulus median. A robust linear baseline correction is applied when drift exceeds baseline noise. PXP zeroing commands are recovered as provenance and compared, but an arbitrary historical offset is not copied blindly to a different acquisition file.

## Special cases

### Pilo ZT8 240515

- K4 before the sensor interruption.
- DH 10-Hz/30-s repeat 2 excluded.
- Later DH 5-Hz/20-s and 2.5-Hz/40-s recovered from DAT and calibrated with K1.
- VH analytical protocols use K1.
- One valid primary trial is sufficient.

### Pilo ZT15 250424

VH 5-Hz/20-s and 2.5-Hz/40-s stored calibrated PXP waves are absent. DAT/raw PXP supplies physiology; the same-date VH calibration recovered from other paired waves/history is applied. Failure to recover a unique calibration omits those points from calibrated robustness and triggers the gate, while raw-voltage analysis remains available.

### Pilo ZT8 250506

VH remains a ventral sample but the K electrode was in stratum oriens near CA2 rather than the usual CA1 stratum radiatum. The row remains included with a layer-specific exclusion sensitivity.
