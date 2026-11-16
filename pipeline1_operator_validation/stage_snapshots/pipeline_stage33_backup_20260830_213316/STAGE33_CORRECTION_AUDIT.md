# Stage 3.3 correction audit

Version `3.3.1-corrected` was produced after a full code audit triggered by an import failure in the earlier bundle.

## Corrected defects

1. `current_mechanism` import moved from `stage33.runtime` to `stage33.phenotypes`.
2. Stage-3.3 stimulation scans now explicitly pass both selected `Kbath_middle_mM` and `epsilon_effective_stim` into `ModelOptions` overrides.
3. Effective `rho_alpha` operators use the validated Stage-3 ratio back-transformation, preserving the geometric mean of `gs` and `gt`.
4. Effective `alpha_s` operators use `alpha_s = gs*Sigma/(wa*F)` and the Stage-3 back-transformation rather than treating `alpha_s` as raw `gs`.
5. Stage-3.1 final source-library phenotype columns are recognized (`baseline_expected_region`, `phenotype_source_group`, `baseline_source_phenotype`, and legacy aliases).
6. Intrinsic hashes include baseline `eps` and gate-family identity and exclude current-specific `Kbath` and `eps_middle`.
7. Structural analysis forces the requested target current and CONTROL condition.
8. Synthesized Stage-3.3 configuration IDs are preserved over legacy structural-worker CIDs.
9. Structural uncertainty payloads explicitly use the seven corrected feature names.
10. Structural defaults fall back to the validated Stage-2 values (300/1800/7200-s memory, residual-gate tests, neutral-direction perturbations, recruitment closures, 180-s sustained analysis).
11. DH structural shortlisting now enforces the configured 150/175-nA gate-retention pass count.
12. Maximin selection no longer fails when `regularized_path_total_cost` is absent.
13. Source-manifold interpolation is restricted to six declared intrinsic effective coordinates and to matching gate families; positive coordinates are interpolated geometrically and the gate midpoint linearly.
14. Stimulation and operator checkpoint directories now include design signatures, preventing silent reuse after code/config/source changes.
15. FIM-null confirmation now uses the Stage-3 intrinsic-effective-6 FIM eigenvectors. Nearby CONTROL FIM weak/null eigenspaces are combined, perturbations are generated in that subspace, and retained alternatives must pass six-current CONTROL and structural checks before the frozen operator is evaluated.
16. Operator-score test fallback no longer assumes `source_configuration_id` exists in minimal synthetic unit-test frames.

## Evidence boundary

These corrections repair implementation semantics. They do not predetermine the Stage-3.3 scientific result. Publication-scale source enrichment, source freezing, operator discovery, basin analysis, confirmation and sequential pharmacology remain computations to be performed on the user's workstation.

## 3.3.2 empty-branch structural hotfix

A user quick-check exposed an untested optional-branch edge case in `run_vh_enrichment_structural`: a VH structural-shortlist CSV could exist with zero eligible rows. The code created `pd.DataFrame([])`, which has no `configuration_id` column, and then attempted `shortlist.merge(frame, on="configuration_id")`, raising `KeyError: 'configuration_id'`.

The hotfix now treats missing or empty optional structural shortlists as valid zero-candidate outcomes. It writes schema-valid empty validation and robust-candidate tables, writes a skipped summary with an explicit reason, and continues the combined DH/VH structural command. The same protection was added to the DH enrichment structural branch and to multi-current profile structural validation when no Core source satisfies the pre-structural gates. The structural validator now audits both DH and VH tables when both exist.
