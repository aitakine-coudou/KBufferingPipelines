# Stage 3.3.4 publication seed-feasibility hotfix

## Purpose

Version 3.3.3 treated `30 DH seeds per origin current` as a hard publication gate. Real publication execution showed that this can terminate Phase A before multi-current qualification even when the pooled seed library may still be capable of producing the actual endpoint required by the analysis: 30 unique six-current DH Core sources.

Version 3.3.4 changes only this intermediate orchestration rule.

- Origin-current selection still targets **up to 30 diverse DH seeds per origin current**.
- Every per-current shortage is preserved in `stage33_DH_origin_current_seed_coverage_full.csv`.
- Publication orchestration now invokes origin-current selection with `--allow-shortage`.
- A new pooled feasibility gate immediately follows selection.
- The run proceeds only if the pooled library has at least 30 unique DH seeds **and** enough independent parent lineages to make the later 20-discovery/10-confirmation split mathematically possible under the final parent cap.
- The later source-freeze requirement remains unchanged: **30 DH Core + 30 VH Core, each six-current/structurally valid**, is still a hard publication gate.

This does not relax CONTROL acceptance, gate policy, structural robustness, effective-distance selection, six-current Core criteria, or discovery/confirmation separation.

## Resume after a v3.3.3 Phase-A origin-seed failure

Do not rerun DH/VH enrichment or structural analysis.

From the pipeline directory:

```bash
CONFIG="configs/stage33_local_publication.json"

python -u run_stage33_publication.py \
  --pipeline-root . \
  --config "$CONFIG" \
  --start-at origin-seeds \
  --through freeze-sources \
  --resume \
  2>&1 | tee stage33_publication_phase_A_resume_v334.log
```

Possible outcomes:

1. `STOP_SOURCE_FEASIBILITY`: the pooled DH seed library has fewer than 30 unique seeds and/or too few parent lineages. This is a genuine source-generation limitation; do not proceed to stimulation by weakening final source criteria.
2. Origin feasibility `PASS_WITH_ORIGIN_STRATUM_SHORTAGE`: the per-current quotas are incomplete but the pooled source library can legitimately proceed to six-current qualification. The run continues automatically.
3. The later `freeze-sources` stage can still stop if fewer than 30 DH Core or 30 VH Core sources survive the complete six-current and structural gates. That remains the primary publication source gate.
