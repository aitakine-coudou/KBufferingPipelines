from __future__ import annotations

from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any
import hashlib
import json

from .constants import CURRENTS_NA, FEATURE_NAMES


@dataclass
class Stage33Config:
    stage2_results: str
    stage3_results: str
    stage31_32_results: str
    output_dir: str

    random_seed: int = 330031
    simulation_dt_ms: float = 25.0
    stimulation_dt_ms: float = 50.0
    n_workers: int = 1

    currents_na: list[int] = field(default_factory=lambda: list(CURRENTS_NA))
    feature_names: list[str] = field(default_factory=lambda: list(FEATURE_NAMES))

    # Stage 3.3A: origin-current DH enrichment, with explicit high-current challenge.
    dh_parent_sources_per_current: int = 12
    dh_sobol_points_per_parent_family_pilot: int = 4
    dh_sobol_points_per_parent_family_full: int = 96
    dh_structural_shortlist_per_current: int = 80
    dh_target_seeds_per_origin_current: int = 30
    dh_max_children_per_parent: int = 4
    dh_challenge_currents_na: list[int] = field(default_factory=lambda: [150, 175])
    dh_gate_end_max_high_current: float = 0.25
    dh_activation_max_high_current: float = 0.25
    dh_mechanism_min_currents: int = 5
    dh_gate_challenge_required_count: int = 2
    dh_min_effective_parameter_distance: float = 0.35

    dh_pkgap_factor_bounds: list[float] = field(default_factory=lambda: [0.05, 1.0])
    dh_alpha_factor_bounds: list[float] = field(default_factory=lambda: [0.10, 1.0])
    dh_rho_factor_bounds: list[float] = field(default_factory=lambda: [0.10, 1.0])
    dh_gate_midpoint_shift_bounds_mM: list[float] = field(default_factory=lambda: [0.0, 120.0])
    dh_gate_slope_factor_bounds: list[float] = field(default_factory=lambda: [0.10, 1.0])
    dh_gki_factor_bounds: list[float] = field(default_factory=lambda: [1.0, 5.0])

    # VH low-current audit and optional CONTROL-only completion.
    vh_low_currents_na: list[int] = field(default_factory=lambda: [50, 75])
    vh_gate_end_min_low_current: float = 0.75
    vh_activation_min_low_current: float = 0.50
    vh_low_current_required_count: int = 2
    vh_required_core_sources: int = 30
    enable_vh_low_current_enrichment_if_shortage: bool = True
    vh_parent_sources: int = 12
    vh_sobol_points_per_parent_family_pilot: int = 4
    vh_sobol_points_per_parent_family_full: int = 64
    vh_pkgap_factor_bounds: list[float] = field(default_factory=lambda: [1.0, 5.0])
    vh_alpha_factor_bounds: list[float] = field(default_factory=lambda: [1.0, 5.0])
    vh_rho_factor_bounds: list[float] = field(default_factory=lambda: [1.0, 5.0])
    vh_gate_midpoint_shift_bounds_mM: list[float] = field(default_factory=lambda: [-100.0, 0.0])
    vh_gate_slope_factor_bounds: list[float] = field(default_factory=lambda: [1.0, 4.0])
    vh_gki_factor_bounds: list[float] = field(default_factory=lambda: [0.20, 1.0])

    # Multi-current stimulation operator.
    stimulation_kbath_half_width_mM: float = 1.0
    stimulation_kbath_n: int = 5
    stimulation_epsilon_n: int = 5
    stimulation_anchor_weight: float = 0.15
    stimulation_smoothness_weight: float = 0.25
    stimulation_failure_penalty: float = 1000.0

    core_n_currents: int = 6
    broad_n_currents: int = 5
    intermediate_min_currents: int = 3
    profile_mechanism_consistency_min: int = 5

    # Legacy 30/30 source-freeze contract (retained for provenance).
    final_sources_per_phenotype: int = 30
    discovery_sources_per_phenotype: int = 20
    confirmation_sources_per_phenotype: int = 10
    final_max_children_per_parent: int = 3
    final_min_effective_parameter_distance: float = 0.40
    prefer_stable_sources: bool = True

    # Stage 3.3.5 realized-Core continuation.  Strict six-current phenotype/
    # structural eligibility remains a hard gate.  Parent lineage and within-
    # phenotype mechanism/parameter distance are diagnostics/sensitivity layers,
    # not biological exclusion criteria.
    realized_core_mode: bool = False
    realized_core_primary_panel: str = "primary"
    realized_core_use_all_strict_eligible: bool = True
    realized_core_lineage_hard_gate: bool = False
    realized_core_distance_hard_gate: bool = False
    realized_core_backup_policy: str = "post_freeze_challenge_only"
    realized_core_backup_structural_audit: bool = True
    realized_core_min_primary_DH: int = 1
    realized_core_min_primary_VH: int = 1
    operator_primary_weighting: str = "source_equal"
    operator_lineage_sensitivity: bool = True
    operator_source_loo: bool = True
    operator_current_loo: bool = True
    operator_lineage_loo_sensitivity: bool = True
    operator_cv_min_training_per_phenotype: int = 2

    # Experimental regional classifier.
    classifier_bootstrap_reps: int = 1000
    classifier_abstain_quantile: float = 0.10
    classifier_primary: str = "shrinkage_lda"
    classifier_sensitivity: str = "shrinkage_qda"

    # Source-manifold audit.
    manifold_source_panel: str = "discovery"
    manifold_neighbors: int = 8
    manifold_interpolation_points: int = 5
    manifold_max_edges_to_simulate: int = 120
    manifold_currents_na: list[int] = field(default_factory=lambda: [50, 100, 175])
    manifold_require_structural: bool = True
    manifold_structural_only_for_control_valid_points: bool = True

    # Final nested operator catalogue and discovery.
    operator_full_range_points: int = 64
    operator_prior_focused_points: int = 128
    operator_identity_and_anchor_points: int = 2
    operator_refinement_points: int = 32
    operator_refinement_seeds_per_family: int = 4
    operator_refinement_seed_min_distance: float = 0.20
    operator_refinement_seed_candidate_pool: int = 32
    operator_sobol_max_power: int = 9  # 2^9=512
    operator_sobol_scrambles: int = 4
    operator_convergence_sources_per_phenotype: int = 4
    operator_basin_jitter_points: int = 64
    operator_basin_top_points_per_family: int = 4
    operator_basin_min_success_fraction: float = 0.10
    operator_basin_relative_performance_floor: float = 0.80
    operator_basin_max_current_coverage_loss: int = 1
    operator_basin_min_robust_fraction: float = 0.50

    pkgap_factor_bounds: list[float] = field(default_factory=lambda: [0.10, 1.0])
    alpha_factor_bounds: list[float] = field(default_factory=lambda: [0.30, 1.0])
    rho_factor_bounds: list[float] = field(default_factory=lambda: [0.30, 1.0])
    gate_midpoint_shift_bounds_mM: list[float] = field(default_factory=lambda: [0.0, 50.0])
    gate_slope_factor_bounds: list[float] = field(default_factory=lambda: [0.25, 1.0])
    gki_factor_log10_bounds: list[float] = field(default_factory=lambda: [-3.0, 0.0])
    exact_zero_gki_test: bool = True

    confirmation_fim_null_perturbations: int = 12
    confirmation_parent_permutation_reps: int = 200
    sequential_barium_gki_n: int = 17

    # Fine-search settings used by the realized-Core continuation config.
    realized_core_operator_full_range_points: int = 512
    realized_core_operator_prior_focused_points: int = 512
    realized_core_operator_total_points_by_dimension: dict[str, int] = field(default_factory=lambda: {"2": 256, "3": 512, "4": 1024})
    realized_core_operator_refinement_points: int = 64
    realized_core_operator_sobol_max_power: int = 10  # 1024
    realized_core_operator_basin_jitter_points: int = 128
    realized_core_operator_basin_top_points_per_family: int = 2
    realized_core_operator_convergence_sources_per_phenotype: int = 4
    realized_core_source_bootstrap_reps: int = 1000

    # Publication orchestration / previous-screen proposal diagnostics.
    prior_use_jeffreys_smoothing: bool = True

    @classmethod
    def load(cls, path: str | Path) -> "Stage33Config":
        payload = json.loads(Path(path).read_text())
        return cls(**payload)

    @property
    def stage2(self) -> Path:
        return Path(self.stage2_results)

    @property
    def stage3(self) -> Path:
        return Path(self.stage3_results)

    @property
    def stage31_32(self) -> Path:
        return Path(self.stage31_32_results)

    @property
    def out(self) -> Path:
        return Path(self.output_dir)

    def ensure_dirs(self) -> dict[str, Path]:
        paths = {
            "root": self.out,
            "tables": self.out / "tables",
            "figures": self.out / "figures",
            "logs": self.out / "logs",
            "checkpoints": self.out / "checkpoints",
            "report": self.out / "report",
        }
        for p in paths.values():
            p.mkdir(parents=True, exist_ok=True)
        return paths

    def digest(self) -> str:
        return hashlib.sha256(
            json.dumps(asdict(self), sort_keys=True, default=str).encode()
        ).hexdigest()

    def save_resolved(self) -> Path:
        self.ensure_dirs()
        path = self.out / "resolved_stage33_config.json"
        path.write_text(json.dumps(asdict(self), indent=2, default=str))
        return path

    def get(self, key: str, default: Any = None) -> Any:
        return getattr(self, key, default)
