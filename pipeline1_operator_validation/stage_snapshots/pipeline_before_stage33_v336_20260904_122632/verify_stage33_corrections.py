#!/usr/bin/env python3
from __future__ import annotations
import argparse, inspect, json
from stage33 import __version__
from stage33 import runtime, structural, stimulation, manifold, confirmation, operators, discovery, sequential
from stage33.stimulation import INTRINSIC_HASH_COLUMNS


def verify() -> dict:
    checks = {}
    checks['version'] = (__version__ == '3.3.3-publication-orchestrated')
    checks['runtime_no_current_mechanism_dependency'] = not hasattr(runtime, 'current_mechanism')
    checks['stimulation_imports_current_mechanism'] = 'current_mechanism' in stimulation.__dict__
    checks['stimulation_hash_includes_eps'] = 'eps' in INTRINSIC_HASH_COLUMNS
    checks['stimulation_hash_includes_gate_family'] = 'switching_function' in INTRINSIC_HASH_COLUMNS
    checks['stimulation_hash_excludes_kbath'] = 'K_bath_value_middle' not in INTRINSIC_HASH_COLUMNS
    checks['stimulation_hash_excludes_eps_middle'] = 'eps_middle' not in INTRINSIC_HASH_COLUMNS
    checks['runtime_uses_kbath_override'] = 'kbath_middle_override' in inspect.getsource(runtime._call_simulate)
    checks['runtime_uses_epsilon_override'] = 'epsilon_stim_override' in inspect.getsource(runtime._call_simulate)
    checks['effective_operator_uses_stage3_set_coordinate'] = 'set_coordinate' in inspect.getsource(runtime.apply_effective_operator)
    checks['structural_forces_target_current'] = 'r["current_na"] = int(current_na)' in inspect.getsource(structural.structural_one)
    checks['structural_passes_feature_names'] = 'u["feature_names"] = list(cfg.feature_names)' in inspect.getsource(structural.structural_one)
    checks['cross_current_challenges_use_nominal_stimulation'] = 'nominal_stimulation_map' in inspect.getsource(__import__('stage33.enrichment', fromlist=['*']).evaluate_synthesis_candidate)
    checks['manifold_declared_effective_coords_only'] = 'coords = ["gki", "Pkgap", "alpha_s", "rho_alpha", "gate_midpoint_mM", "gate_midpoint_slope_per_mM"]' in inspect.getsource(manifold.run_edge_interpolation_audit)
    checks['manifold_runs_structural_audit'] = 'structural_one' in inspect.getsource(manifold.run_edge_interpolation_audit)
    checks['manifold_preserves_confirmation_holdout'] = 'manifold_source_panel' in inspect.getsource(manifold.build_source_graph)
    checks['prior_supports_jeffreys_smoothing'] = 'prior_use_jeffreys_smoothing' in inspect.getsource(operators.build_previous_screen_prior)
    checks['refinement_seed_distance_is_enforced'] = 'operator_refinement_seed_min_distance' in inspect.getsource(operators._select_diverse_seed)
    checks['basin_creates_confirmatory_registry'] = 'stage33_confirmatory_operator_registry.csv' in inspect.getsource(discovery.run_operator_basins)
    checks['confirmation_requires_basin_registry'] = 'stage33_confirmatory_operator_registry.csv' in inspect.getsource(confirmation._preferred_points)
    checks['confirmation_has_parent_lineage_permutation'] = '_parent_lineage_permutation_null' in confirmation.__dict__
    checks['fim_null_uses_eigenvectors'] = '_weak_subspace' in confirmation.__dict__ and 'FIM_intrinsic_effective6_eigenspectra.csv' in inspect.getsource(confirmation._fim_tables)
    checks['fim_null_requires_structural'] = 'structural_one' in inspect.getsource(confirmation.run_fim_null_robustness)
    checks['sequential_uses_confirmatory_registry'] = 'stage33_confirmatory_operator_registry.csv' in inspect.getsource(sequential.run_sequential_barium)
    status = all(checks.values())
    return {'stage33_version': __version__, 'checks': checks, 'status': 'PASS' if status else 'FAIL'}


def main() -> int:
    ap = argparse.ArgumentParser(description='Verify publication-critical Stage-3.3 implementation corrections.')
    ap.parse_args()
    result = verify()
    print(json.dumps(result, indent=2))
    return 0 if result['status'] == 'PASS' else 1


if __name__ == '__main__':
    raise SystemExit(main())
