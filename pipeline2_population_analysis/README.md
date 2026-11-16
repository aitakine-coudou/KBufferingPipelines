# Pipeline 2 — population analysis of extracellular K⁺ dynamics

Statistical analysis of the full experimental cohort: Control and pilocarpine
animals across ZT3 / ZT8 / ZT15, in dorsal (DH) and ventral (VH) hippocampus.
Where Pipelines 1 and 3 work on the model, this one works on the recordings.

The raw recordings are large and live outside the repository — see `../DATA.md`.
Everything needed to read, re-run and audit the analysis is here.

## Statistical design

The **animal** is the biological replicate. Trial 1 and Trial 2 quantify
repeatability and are aggregated before any between-animal inference; technical
repeats never increase biological *n*. DH and VH are paired only within the same
animal, and Control and pilocarpine are independent cohorts.

The primary efficacy measure is EF = R₂₅₋₇₅ / C₇₅₋₂₅, with inference on log(EF).
Major effects carry whole-animal bootstrap intervals and exact small-N
randomization tests. Cross-ZT confirmatory inference uses each complete animal's
paired regional contrast Dᵢ = log(EF_VH,ᵢ) − log(EF_DH,ᵢ) followed by an
independent-cohort Condition × ZT model; the row-level Condition × Region × ZT
model is retained as a sensitivity analysis, not the primary test.

Voltage-domain and exact historical concentration-domain analyses are run
separately. Physical mM and absolute resting K are explicitly **not** certified.

## Layout

| Path | What it is |
|---|---|
| `analysis/` | The analysis package — `src/`, `config/`, `tests/`, `bin/`, `docs/`, and the terminal runbook. Start at `analysis/README_FULL_DATASET.md`. |
| `analysis_clarified_v2/` | An earlier clarified revision of the same pipeline, kept for comparison. |
| `release_r9_numerical/` | The checksum-frozen R9 numerical release: results, statistics, sensitivities, sample sizes, reference and acceptance review. |
| `appendix_b/` | Appendix B delivery — `appendix_b.tex` (importable body), figures, tables, `Appendix_B.pdf`, and the directional-extension analysis. |
| `reports/handover/` | 24 stage reports: cohort ingress, calibration chains, audits, regression plans, acceptance. |
| `reports/updated_handover/` | The October revision — resolved data ledger, authority note, intro and synthesis pieces. |
| `specs/` | Original prompts, `AGENTS.md` development rules, reconciliation specs, setup notes. |
| `deliveries/` | Small packaged ZT3 deliveries kept as shipped. |

## Running it

```bash
cd analysis
./bootstrap_environment.sh          # creates the venv, installs requirements
./run_full_dataset.sh --data-root /path/to/recordings
```

`FULL_DATASET_TERMINAL_RUNBOOK.md` is the step-by-step version, and
`config/` holds the cohort and protocol definitions. The source hierarchy per
animal is: the stored calibrated K wave in the PXP (`ExactHistoricalK`), then the
raw K-electrode PXP wave (`VoltagePXP`), with DAT/ABF only for audit or a
separately configured fallback. No single calibration equation is imposed across
dates.

## Verifying the release

`release_r9_numerical/` can be checked without any scientific dependency or
access to the recordings:

```bash
python3 release_r9_numerical/reproducibility/verify_release.py
```

Read `release_r9_numerical/results/SCIENTIFIC_ACCEPTANCE.md` and
`RELEASE_STATUS.json` first. The authoritative animal-protocol database is
`release_r9_numerical/data/animal_protocol_metrics.csv`; complete phenotype
vectors are in `animal_region_phenotype_vectors.csv`. Six ZT×Region strata show
both conditions, giving twelve group cells per domain.
