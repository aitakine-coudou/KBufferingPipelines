#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json

from stage33.config import Stage33Config
from stage33.differential_sensitivity import (
    DS_VERSION,
    DEFAULT_GKI_GRID,
    DEFAULT_MFA_LAMBDAS,
    bootstrap_candidate_profiles,
    bootstrap_targeted_outputs,
    build_joint_profile_bootstrap_registry,
    build_review_packet,
    preflight_differential_sensitivity,
    rescore_convergence_predictions,
    run_barium_exact_zero_sweep,
    run_exact_old_mfa_audit,
    run_mfa_sensitivity_ray,
)
from stage33.differential_sensitivity_plots import plot_differential_sensitivity


STAGES = [
    "preflight",
    "rescore",
    "profile-bootstrap",
    "bootstrap-candidates",
    "old-mfa",
    "mfa-ray",
    "bootstrap-targeted",
    "review",
    "figures",
    "barium-zero",
    "bootstrap-barium",
    "final-review",
    "final-figures",
]


def _float_list(raw: str | None, default) -> list[float]:
    if raw is None:
        return list(default)
    values = [float(x.strip()) for x in raw.split(",") if x.strip()]
    if not values:
        raise ValueError("A numeric list argument was empty")
    return values


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Stage 3.3.6 uncertainty-aware whole-profile and differential-sensitivity audit. "
            "The rescore and bootstrap stages reuse saved predictions and run no ODE simulations."
        )
    )
    parser.add_argument("--config", required=True)
    parser.add_argument("--start-at", choices=STAGES, default="preflight")
    parser.add_argument("--through", choices=STAGES, default="review")
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--ray-candidate-pool", type=int, default=128)
    parser.add_argument("--ray-cosine-threshold", type=float, default=0.98)
    parser.add_argument("--profile-bootstrap-reps", type=int, default=None)
    parser.add_argument("--mfa-lambdas", help="Comma-separated lambda values. Default: 0,0.05,...,1")
    parser.add_argument("--gki-grid", help="Comma-separated exact/near-zero Kir factors")
    parser.add_argument("--barium-top-families", type=int, default=2)
    parser.add_argument("--approve-targeted-mfa-simulations", action="store_true")
    parser.add_argument("--approve-barium-zero-sweep", action="store_true")
    parser.add_argument(
        "--allow-documented-old-mfa-fallback",
        action="store_true",
        help=(
            "Permit the documented approximate Stage-3.2 MFA factors only when the exact saved point "
            "cannot be recovered. This is off by default."
        ),
    )
    args = parser.parse_args()

    cfg = Stage33Config.load(args.config)
    if not cfg.realized_core_mode:
        raise RuntimeError("This audit requires the Stage-3.3.5 realized-Core configuration")
    i0 = STAGES.index(args.start_at)
    i1 = STAGES.index(args.through)
    if i0 > i1:
        raise ValueError("--start-at occurs after --through")
    selected = STAGES[i0:i1 + 1]
    print(json.dumps({
        "version": DS_VERSION,
        "stages": selected,
        "no_new_ODE_phases": [
            "preflight", "rescore", "profile-bootstrap", "bootstrap-candidates",
            "bootstrap-targeted", "review", "figures", "bootstrap-barium",
            "final-review", "final-figures",
        ],
        "targeted_ODE_phases": ["old-mfa", "mfa-ray", "barium-zero"],
        "strict_acceptance": "fixed 7-D chi-square radius",
        "predictive_diagnostic": "current/region-specific empirical LOO-CV radius",
        "whole_profile_primary": "equal-current regional Gaussian log-likelihood margin",
        "whole_profile_sensitivity": "inverse empirical LOO-CV radius-squared weighting",
        "hypotheses": ["H0 identical point", "H1 shared direction/different magnitude", "H2 shared family/separate points", "H3 independent family/point"],
    }, indent=2))

    for stage in selected:
        print(f"\n=== {stage} ===", flush=True)
        if stage == "preflight":
            result = preflight_differential_sensitivity(cfg)
        elif stage == "rescore":
            result = rescore_convergence_predictions(
                cfg,
                ray_candidate_pool=args.ray_candidate_pool,
                ray_cosine_threshold=args.ray_cosine_threshold,
            )
        elif stage == "profile-bootstrap":
            result = build_joint_profile_bootstrap_registry(cfg, reps=args.profile_bootstrap_reps)
        elif stage == "bootstrap-candidates":
            result = bootstrap_candidate_profiles(cfg)
        elif stage == "old-mfa":
            if not args.approve_targeted_mfa_simulations:
                print("STOP_APPROVAL_REQUIRED: add --approve-targeted-mfa-simulations for the 120-simulation exact old-MFA audit.")
                return
            result = run_exact_old_mfa_audit(
                cfg,
                resume=args.resume,
                allow_approximate_fallback=args.allow_documented_old_mfa_fallback,
            )
        elif stage == "mfa-ray":
            if not args.approve_targeted_mfa_simulations:
                print("STOP_APPROVAL_REQUIRED: add --approve-targeted-mfa-simulations for the MFA sensitivity-ray simulations.")
                return
            result = run_mfa_sensitivity_ray(
                cfg,
                lambdas=_float_list(args.mfa_lambdas, DEFAULT_MFA_LAMBDAS),
                resume=args.resume,
                allow_approximate_fallback=args.allow_documented_old_mfa_fallback,
            )
        elif stage in {"bootstrap-targeted", "bootstrap-barium"}:
            result = bootstrap_targeted_outputs(cfg)
        elif stage in {"review", "final-review"}:
            result = build_review_packet(cfg)
        elif stage in {"figures", "final-figures"}:
            result = plot_differential_sensitivity(cfg)
        elif stage == "barium-zero":
            if not args.approve_barium_zero_sweep:
                print("STOP_APPROVAL_REQUIRED: add --approve-barium-zero-sweep for the exact-zero/near-zero Kir audit.")
                return
            result = run_barium_exact_zero_sweep(
                cfg,
                gki_grid=_float_list(args.gki_grid, DEFAULT_GKI_GRID),
                top_families=args.barium_top_families,
                resume=args.resume,
            )
        else:
            raise ValueError(stage)
        print(json.dumps(result, indent=2, default=str), flush=True)


if __name__ == "__main__":
    main()
