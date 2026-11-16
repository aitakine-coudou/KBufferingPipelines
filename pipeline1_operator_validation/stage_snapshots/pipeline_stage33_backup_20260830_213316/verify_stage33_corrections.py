from __future__ import annotations
import inspect, json
from stage33 import __version__
from stage33 import runtime, structural, stimulation, manifold, confirmation
from stage33.stimulation import INTRINSIC_HASH_COLUMNS

checks = {}
checks['version'] = (__version__ == '3.3.2-empty-safe')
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
checks['manifold_declared_effective_coords_only'] = 'coords = ["gki", "Pkgap", "alpha_s", "rho_alpha", "gate_midpoint_mM", "gate_midpoint_slope_per_mM"]' in inspect.getsource(manifold.run_edge_interpolation_audit)
checks['fim_null_uses_eigenvectors'] = '_weak_subspace' in confirmation.__dict__ and 'FIM_intrinsic_effective6_eigenspectra.csv' in inspect.getsource(confirmation._fim_tables)
checks['fim_null_requires_structural'] = 'structural_one' in inspect.getsource(confirmation.run_fim_null_robustness)
status = all(checks.values())
print(json.dumps({'stage33_version': __version__, 'checks': checks, 'status': 'PASS' if status else 'FAIL'}, indent=2))
if not status:
    raise SystemExit(1)
