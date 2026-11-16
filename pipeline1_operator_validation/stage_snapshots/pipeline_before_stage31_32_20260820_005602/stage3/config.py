from __future__ import annotations

from dataclasses import asdict, dataclass, field
from pathlib import Path
import hashlib
import json


@dataclass
class Stage3Config:
    stage2_results: str
    output_dir: str

    random_seed: int = 20260816
    sensitivity_dt_ms: float = 25.0
    sensitivity_relative_step: float = 0.02
    identifiability_per_db: int = 20
    identifiability_max_total: int | None = None
    identifiability_weights: dict[str, float] = field(
        default_factory=lambda: {"mechanism": 0.50, "parameter": 0.30, "Ko": 0.20}
    )

    parameter_radii: tuple[float, ...] = (0.5, 1.0, 1.5, 2.0, 3.0)
    parameter_near_quantile: float = 0.95
    parameter_far_quantile: float = 0.75

    mechanism_neighbourhoods_per_current: int = 5
    sources_per_neighbourhood: int = 10

    operator_dt_ms: float = 50.0
    operator_timeout_s: float = 8.0
    operator_safe_integrator: bool = False
    operator_sobol_points_pilot: int = 32
    operator_sobol_points_full: int = 256
    operator_local_refine_points: int = 32
    operator_pilot_current_na: int = 100
    operator_pilot_sources_per_neighbourhood: int = 2

    pkgap_factor_bounds: tuple[float, float] = (0.10, 1.00)
    alpha_s_factor_bounds: tuple[float, float] = (0.30, 1.00)
    rho_alpha_factor_bounds: tuple[float, float] = (0.30, 1.00)
    gate_midpoint_shift_bounds_mM: tuple[float, float] = (0.0, 50.0)
    gate_slope_factor_bounds: tuple[float, float] = (0.25, 1.00)
    gkir_factor_bounds: tuple[float, float] = (0.00, 1.00)

    anchor_pkgap_factor: float = 0.30
    anchor_alpha_s_factor: float = 0.30
    anchor_rho_alpha_factor: float = 0.30
    anchor_gate_midpoint_shift_mM: float = 20.0
    anchor_gate_slope_factor: float = 0.50
    anchor_gkir_factor: float = 0.10

    mechanism_distance_threshold: float = 2.0
    Ko_distance_threshold: float = 2.0

    @classmethod
    def load(cls, path: str | Path) -> "Stage3Config":
        payload = json.loads(Path(path).read_text())
        tuple_fields = (
            "parameter_radii",
            "pkgap_factor_bounds",
            "alpha_s_factor_bounds",
            "rho_alpha_factor_bounds",
            "gate_midpoint_shift_bounds_mM",
            "gate_slope_factor_bounds",
            "gkir_factor_bounds",
        )
        for name in tuple_fields:
            if name in payload:
                payload[name] = tuple(payload[name])
        return cls(**payload)

    def save(self, path: str | Path) -> None:
        Path(path).write_text(json.dumps(asdict(self), indent=2, sort_keys=True))

    def digest(self) -> str:
        text = json.dumps(asdict(self), sort_keys=True, default=str)
        return hashlib.sha256(text.encode()).hexdigest()

    @property
    def stage2(self) -> Path:
        return Path(self.stage2_results).expanduser().resolve()

    @property
    def out(self) -> Path:
        return Path(self.output_dir).expanduser().resolve()
