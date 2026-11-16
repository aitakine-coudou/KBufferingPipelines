# Stage 3.2.2 — bidirectional Kir-rectification BARIUM operator patch

This overlay supersedes the earlier directional `rectification-required` patch. Install this overlay directly on the original Stage-3.1/3.2 extension; do not install both patches.

## Scientific correction

The previous directional patch constrained every rectification-active BARIUM point to a smaller rectification slope and a negative shift. In the implemented Kir gate

```text
R(x) = 1 / (1 + exp((x - Vshift) / srect)),  x = V - EK,
```

that choice generally strengthened inward rectification and reduced outward Kir availability in the relevant depolarized driving-force range. The requested analysis is instead bidirectional: the screen must include both reduced and strengthened inward rectification.

The active search now uses:

```text
kir_rectification_slope_factor: 0.50 to 2.00
kir_rectification_shift_mV:    -30 to +30 mV
```

The identity point `(1.0, 0.0)` remains a no-perturbation control. The exploratory anchor is deliberately placed in the reduced-inward-rectification direction:

```text
slope factor = 1.50
shift        = +15 mV
```

The global Sobol screen still samples both directions around identity.

Because the effect of slope and shift depends on the trajectory's `V-EK`, the patch adds an audit-only probe metric:

```text
rectification probe ratio = gate(-20 mV) / gate(+20 mV)
```

A lower ratio indicates reduced inward rectification at those fixed probes; a higher ratio indicates strengthened inward rectification. This probe is not used instead of simulated Kir current and does not determine acceptance.

## Operator architecture retained

The total remains 20 shared families:

```text
6 MFA shared spatial/gate primary families
6 BARIUM rectification-required families, gki fixed, bidirectional rectification
6 BARIUM gki-reduction sensitivity-test families
2 BARIUM combined gki + bidirectional-rectification sensitivity-test families
```

The obsolete `barium_spatial_only_null` family remains removed.

## Files replaced

```text
stage31/config.py
stage32/operators.py
stage32/postprocess.py
stage32/plots.py
validate_stage31_32.py
tests/test_stage31_32.py
```

The overlay adds:

```text
verify_stage32_bidirectional_rectification.py
README_STAGE32_BIDIRECTIONAL_RECTIFICATION_PATCH.md
```

## Required rerun

Stage 3.1 source completion remains valid. Archive or remove only the active `stage32/` result directory, install this overlay, compile, run tests, run the verifier, and rerun the Stage-3.2 pilot before starting the publication-scale screen.

## Verification command

```bash
python verify_stage32_bidirectional_rectification.py \
  --config configs/stage31_32_publication.json
```

The verifier checks:

- exactly 20 families;
- no BARIUM spatial-only null family;
- six fixed-`gki` rectification families;
- six `gki`-reduction families;
- two combined `gki + rectification` families;
- rectification bounds straddling identity;
- Sobol points producing both lower and higher probe ratios than nominal;
- the anchor reducing inward rectification at the fixed probe;
- expected full-screen and refinement row counts when the source library is present.

## Interpretation boundary

This is an exploratory reduced-model analysis of the Kir rectification curve. It is not a molecular model of barium binding. Direction should be interpreted from the resulting current and trajectory metrics, not solely from the sign of one rectification parameter.
