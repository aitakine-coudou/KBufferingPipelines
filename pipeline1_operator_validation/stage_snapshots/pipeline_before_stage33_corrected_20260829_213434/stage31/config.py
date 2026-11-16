from __future__ import annotations

from dataclasses import asdict, dataclass, field
from pathlib import Path
import hashlib
import json


@dataclass
class Stage31Config:
    """Configuration for the read-only Stage 3.1/3.2 extension.

    Stage 3.1 reads Stage 1, Stage 2 and Stage 3 products, but writes only to
    ``output_dir``. Stage 3.2 reads the Stage 3.1 source library and writes to
    the same independent output root.
    """

    stage1_results: str
    stage2_results: str
    stage3_results: str
    output_dir: str

    random_seed: int = 20260819

    # Common simulation settings.
    simulation_dt_ms: float = 25.0
    safe_integrator: bool = False
    simulation_timeout_s: float = 8.0
    safe_integrator_max_nfev: int = 80000

    # Cross-condition recovery from current MFA databases.
    crossfit_source_conditions: tuple[str, ...] = ("MFA",)
    crossfit_top_n_per_db: int = 300
    crossfit_profile_limit_per_db: int | None = None

    # Source-phenotype scoring.
    source_vh_fraction_threshold: float = 2.0 / 3.0
    source_dh_fraction_threshold: float = 2.0 / 3.0
    source_spatial_readiness_threshold: float = 0.67
    source_vh_proximal_threshold: float = 0.55
    source_recruitment_quantile: float = 2.0 / 3.0

    # Mechanism-directed source synthesis.
    enrichment_parent_sources_per_current: int = 12
    enrichment_sobol_points_pilot: int = 8
    enrichment_sobol_points_full: int = 96
    enrichment_structural_shortlist_per_current: int = 80
    enrichment_include_gki_reduction_test: bool = True
    enrichment_include_rectification_test: bool = True

    synthesis_pkgap_factor_bounds: tuple[float, float] = (1.0, 4.0)
    synthesis_alpha_s_factor_bounds: tuple[float, float] = (1.0, 8.0)
    synthesis_rho_alpha_factor_bounds: tuple[float, float] = (1.0, 4.0)
    synthesis_gate_midpoint_shift_bounds_mM: tuple[float, float] = (-50.0, 0.0)
    synthesis_gate_slope_factor_bounds: tuple[float, float] = (0.5, 4.0)
    synthesis_gki_factor_bounds: tuple[float, float] = (0.50, 1.00)
    synthesis_kir_rectification_slope_factor_bounds: tuple[float, float] = (0.50, 2.00)
    synthesis_kir_rectification_shift_bounds_mV: tuple[float, float] = (-30.0, 20.0)

    # Structural validation of newly recovered/generated candidates.
    structural_simulation_dt_ms: float = 25.0
    structural_lambda_s_timescales_s: tuple[float, ...] = (300.0, 1800.0, 7200.0)
    structural_residual_r0_values: tuple[float, ...] = (0.0, 0.01, 0.05)
    structural_v0_q_values_mM: tuple[float, ...] = (-5.0, -1.0, 0.0, 1.0, 5.0)
    structural_alternative_recruitment: tuple[str, ...] = (
        "original_signed",
        "positive_part",
        "saturating_positive",
    )
    structural_mechanism_distance_threshold: float = 0.25
    structural_sustained_bath_duration_s: float = 600.0
    structural_sustained_dt_ms: float = 50.0

    # Final baseline-phenotype source library.
    source_library_per_current_per_region: int = 30
    source_library_prefer_stable: bool = True
    source_library_allow_vh_proximal: bool = True

    # Stage 3.2 shared-operator search.
    operator_dt_ms: float = 50.0
    operator_timeout_s: float = 8.0
    operator_safe_integrator: bool = False
    operator_sobol_points_pilot: int = 16
    operator_sobol_points_full: int = 192
    operator_local_refine_points: int = 32
    operator_pilot_current_na: int = 100
    operator_pilot_sources_per_region: int = 5

    operator_pkgap_factor_bounds: tuple[float, float] = (0.10, 1.00)
    operator_alpha_s_factor_bounds: tuple[float, float] = (0.30, 1.00)
    operator_rho_alpha_factor_bounds: tuple[float, float] = (0.30, 1.00)
    operator_gate_midpoint_shift_bounds_mM: tuple[float, float] = (0.0, 50.0)
    operator_gate_slope_factor_bounds: tuple[float, float] = (0.25, 1.00)
    operator_gki_factor_bounds: tuple[float, float] = (0.00, 1.00)
    operator_kir_rectification_slope_factor_bounds: tuple[float, float] = (0.50, 2.00)
    operator_kir_rectification_shift_bounds_mV: tuple[float, float] = (-30.0, 30.0)

    anchor_pkgap_factor: float = 0.30
    anchor_alpha_s_factor: float = 0.30
    anchor_rho_alpha_factor: float = 0.30
    anchor_gate_midpoint_shift_mM: float = 20.0
    anchor_gate_slope_factor: float = 0.50
    anchor_gki_factor: float = 0.10
    anchor_kir_rectification_slope_factor: float = 1.50
    anchor_kir_rectification_shift_mV: float = 15.0

    # Regional interpretation. Joint acceptance is retained, but specificity and
    # closeness are reported separately.
    regional_closeness_margin: float = 0.05

    # Shared operator selection criterion. A minimum rewards operators that work
    # in both baseline phenotype groups rather than only one group.
    shared_operator_primary_metric: str = "balanced_expected_pass_fraction"

    @classmethod
    def load(cls, path: str | Path) -> "Stage31Config":
        payload = json.loads(Path(path).read_text())
        tuple_fields = (
            "crossfit_source_conditions",
            "synthesis_pkgap_factor_bounds",
            "synthesis_alpha_s_factor_bounds",
            "synthesis_rho_alpha_factor_bounds",
            "synthesis_gate_midpoint_shift_bounds_mM",
            "synthesis_gate_slope_factor_bounds",
            "synthesis_gki_factor_bounds",
            "synthesis_kir_rectification_slope_factor_bounds",
            "synthesis_kir_rectification_shift_bounds_mV",
            "structural_lambda_s_timescales_s",
            "structural_residual_r0_values",
            "structural_v0_q_values_mM",
            "structural_alternative_recruitment",
            "operator_pkgap_factor_bounds",
            "operator_alpha_s_factor_bounds",
            "operator_rho_alpha_factor_bounds",
            "operator_gate_midpoint_shift_bounds_mM",
            "operator_gate_slope_factor_bounds",
            "operator_gki_factor_bounds",
            "operator_kir_rectification_slope_factor_bounds",
            "operator_kir_rectification_shift_bounds_mV",
        )
        for field_name in tuple_fields:
            if field_name in payload:
                payload[field_name] = tuple(payload[field_name])
        return cls(**payload)

    def save(self, path: str | Path) -> None:
        Path(path).write_text(json.dumps(asdict(self), indent=2, sort_keys=True))

    def digest(self) -> str:
        text = json.dumps(asdict(self), sort_keys=True, default=str)
        return hashlib.sha256(text.encode()).hexdigest()

    @property
    def stage1(self) -> Path:
        return Path(self.stage1_results).expanduser().resolve()

    @property
    def stage2(self) -> Path:
        return Path(self.stage2_results).expanduser().resolve()

    @property
    def stage3(self) -> Path:
        return Path(self.stage3_results).expanduser().resolve()

    @property
    def out(self) -> Path:
        return Path(self.output_dir).expanduser().resolve()
