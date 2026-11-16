# Stage 3.2 bidirectional rectification patch — implementation test report

The overlay was applied to the supplied core pipeline plus the Stage-3 and Stage-3.1/3.2 extensions.

## Compilation

```text
python -m compileall -q stage31 stage32 validate_stage31_32.py \
  verify_stage32_bidirectional_rectification.py tests/test_stage31_32.py
```

Result: PASS.

## Stage-3.1/3.2 tests

```text
14 passed
```

## Combined Stage-3 + Stage-3.1/3.2 tests

```text
23 passed
```

## Design verifier

Result: PASS.

Verified:

- 20 operator families;
- 6 MFA primary families;
- 6 fixed-gki bidirectional rectification BARIUM families;
- 6 gki-reduction BARIUM families;
- 2 combined gki + bidirectional rectification BARIUM families;
- no spatial-only BARIUM null family;
- slope-factor range 0.50–2.00;
- shift range -30 to +30 mV;
- Sobol designs include lower and higher inward/outward probe ratios than nominal;
- exploratory anchor reduces inward rectification at the fixed ±20 mV probe.
