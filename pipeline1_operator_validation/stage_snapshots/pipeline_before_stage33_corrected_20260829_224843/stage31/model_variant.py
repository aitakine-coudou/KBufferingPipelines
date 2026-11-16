from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Mapping
import math
import warnings

import numpy as np
from scipy.integrate import odeint, solve_ivp
from scipy.optimize import root
from scipy.special import expit, exprel

from astrodeg.config import NOMINAL_KBATH, PROTOCOL_MS
from astrodeg.model import F, KA0, KO0, SIGMA


@dataclass(frozen=True)
class VariantModelOptions:
    """Model options plus an exploratory Kir-rectification variant.

    The default values reproduce the core model exactly:

    ``IKir = gkir*sqrt(Ko)*(V-EK)/(1+exp((V-EK)/19.2))``.

    ``kir_rectification_shift_mV`` and ``kir_rectification_slope_mV`` alter only
    the rectification term; they do not change the nominal ``gki`` parameter.
    This branch is exploratory and must not be described as a direct molecular
    model of Kir4.1 regulation or barium binding.
    """

    coordinates: str = "G"
    lambda_s_per_s: float = 0.0
    residual_r0: float = 0.0
    recruitment_loading: str = "original_signed"
    loading_scale_mM: float = 5.0
    constant_bath_mM: float | None = None
    use_nominal_kbath: bool = False
    gap_multiplier: float = 1.0
    pkgap_multiplier: float = 1.0
    kir_multiplier: float = 1.0
    gk_multiplier: float = 1.0
    gs_multiplier: float = 1.0
    gt_multiplier: float = 1.0
    kbath_middle_override: float | None = None
    epsilon_stim_override: float | None = None
    kir_rectification_slope_mV: float = 19.2
    kir_rectification_shift_mV: float = 0.0


def options_from_row(row: Mapping[str, Any], **overrides: Any) -> VariantModelOptions:
    slope = float(row.get("kir_rectification_slope_mV", 19.2))
    shift = float(row.get("kir_rectification_shift_mV", 0.0))
    payload = {
        "kir_rectification_slope_mV": slope,
        "kir_rectification_shift_mV": shift,
        **overrides,
    }
    return VariantModelOptions(**payload)


def _finite(row: Mapping[str, Any], key: str, default: float) -> float:
    try:
        value = float(row.get(key, default))
    except Exception:
        return float(default)
    return value if np.isfinite(value) else float(default)


def row_params(
    row: Mapping[str, Any],
    experiment: str | None = None,
    current_na: int | None = None,
    options: VariantModelOptions | None = None,
) -> dict:
    o = options or options_from_row(row)
    exp = str(experiment or row.get("experiment", "CONTROL")).upper()
    cur = int(current_na or row.get("current_na", 125))
    switch = row.get("switching_function", "sigmoid")
    if not isinstance(switch, str):
        raise ValueError(f"undecoded switching_function={switch!r}")
    kb = (
        float(o.kbath_middle_override)
        if o.kbath_middle_override is not None
        else (
            NOMINAL_KBATH[cur]
            if o.use_nominal_kbath
            else _finite(row, "K_bath_value_middle", NOMINAL_KBATH[cur])
        )
    )
    base_pk = _finite(row, "pk", 3e-5)
    base_d = _finite(row, "d", 1.0) * o.gap_multiplier
    slope = float(o.kir_rectification_slope_mV)
    if not np.isfinite(slope) or slope <= 0:
        raise ValueError(f"kir_rectification_slope_mV must be positive; found {slope}")
    shift = float(o.kir_rectification_shift_mV)
    if not np.isfinite(shift):
        raise ValueError(f"kir_rectification_shift_mV must be finite; found {shift}")
    return {
        "experiment": exp,
        "current_na": cur,
        "Cm": _finite(row, "ca", 400.0),
        "gkir": _finite(row, "gki", 1.0) * o.kir_multiplier,
        "gk": _finite(row, "g_k_a", 0.0) * o.gk_multiplier,
        "gl": _finite(row, "gl_a", 0.01),
        "Vl": _finite(row, "Va_l", -70.0),
        "Vs": _finite(row, "Va_s", -90.0),
        "wa": _finite(row, "w_a", 2000.0),
        "wo": _finite(row, "wo", 1500.0),
        "wo_middle": _finite(row, "wo_middle", 1.0),
        "eps": _finite(row, "eps", 1e-3),
        "eps_middle": _finite(row, "eps_middle", 1.0),
        "Pk": base_pk,
        "d": base_d,
        "Pkgap": base_pk * base_d * o.pkgap_multiplier,
        "gt": _finite(row, "gt", 6.0) * o.gt_multiplier,
        "gs": _finite(row, "gs", 6.5) * o.gs_multiplier,
        "zth": _finite(row, "zth", 0.2),
        "zs": _finite(row, "zs", 0.05),
        "switch": switch,
        "hill_n": _finite(row, "hill_coefficient", 2.0),
        "hill_Kd": _finite(row, "K_d", 1.0),
        "kb_mid": kb,
        "kir_rectification_slope_mV": slope,
        "kir_rectification_shift_mV": shift,
        "options": o,
    }


def protocol(t: float, p: Mapping[str, Any]) -> tuple[float, float, float]:
    o: VariantModelOptions = p["options"]
    if o.constant_bath_mM is not None:
        return float(o.constant_bath_mM), float(p["eps"]), float(p["wo"])
    _, on, off, _ = PROTOCOL_MS[p["experiment"]]
    index = 0 if t < on else (1 if t < off else 2)
    eps_eff = (
        float(o.epsilon_stim_override)
        if index == 1 and o.epsilon_stim_override is not None
        else p["eps"] * (p["eps_middle"] if index == 1 else 1.0)
    )
    return (KO0, p["kb_mid"], KO0)[index], eps_eff, p["wo"] * (
        p["wo_middle"] if index == 1 else 1.0
    )


def gap_kernel(phi: float, ka: float, syncytium_ka: float = KA0) -> float:
    return -(
        (ka * math.exp(float(np.clip(-phi, -700, 700)))) - syncytium_ka
    ) / float(exprel(-phi))


def gate(t_state: float, p: Mapping[str, Any], r0: float = 0.0) -> tuple[float, float]:
    if p["switch"] == "sigmoid":
        base = float(expit((t_state - p["zth"]) * p["zs"]))
        derivative = p["zs"] * base * (1.0 - base)
    elif p["switch"] == "tanh":
        u = (t_state - p["zth"]) * p["zs"]
        th = math.tanh(float(np.clip(u, -350, 350)))
        base = 0.5 * (1.0 + th)
        derivative = 0.5 * p["zs"] * (1.0 - th * th)
    elif p["switch"] == "hill":
        x = max(t_state, 0.0)
        n = p["hill_n"]
        kd = p["hill_Kd"]
        denominator = kd**n + x**n
        base = x**n / denominator if denominator > 0 else 0.0
        derivative = (
            n * kd**n * x ** (n - 1.0) / denominator**2
            if x > 0 and denominator > 0
            else 0.0
        )
    else:
        raise ValueError(p["switch"])
    return r0 + (1.0 - r0) * base, (1.0 - r0) * derivative


def load_factor(x_state: float, o: VariantModelOptions) -> float:
    if o.recruitment_loading == "original_signed":
        return x_state
    if o.recruitment_loading == "no_X":
        return 1.0
    positive = 0.5 * (x_state + math.sqrt(x_state * x_state + 1e-8))
    if o.recruitment_loading == "positive_part":
        return positive
    if o.recruitment_loading == "saturating_positive":
        return o.loading_scale_mM * positive / (o.loading_scale_mM + positive)
    raise ValueError(o.recruitment_loading)


def components(state: np.ndarray, t: float, p: Mapping[str, Any]) -> dict[str, float]:
    voltage, t_state, s_state, fourth = map(float, state)
    x_state = t_state + s_state
    ka = KA0 + x_state
    kbath, epsilon, wo = protocol(t, p)
    beta = p["wa"] / wo
    o: VariantModelOptions = p["options"]
    if o.coordinates == "G":
        g_state = fourth
        y_state = g_state + beta * s_state
        ko = KO0 - beta * t_state + g_state
    elif o.coordinates == "Y":
        y_state = fourth
        g_state = y_state - beta * s_state
        ko = KO0 - beta * x_state + y_state
    else:
        raise ValueError(o.coordinates)

    physical = bool(
        np.isfinite([voltage, t_state, s_state, fourth, ka, ko]).all()
        and ka > 0
        and ko > 0
    )
    ka_eval = max(ka, 1e-9)
    ko_eval = max(ko, 1e-9)
    ek = 25.7 * math.log(ko_eval / ka_eval)
    driving = voltage - ek

    rect_argument = (
        driving - p["kir_rectification_shift_mV"]
    ) / p["kir_rectification_slope_mV"]
    ikir = (
        p["gkir"]
        * math.sqrt(ko_eval)
        * driving
        / (1.0 + math.exp(float(np.clip(rect_argument, -700, 700))))
    )
    ik = p["gk"] * driving
    phi = 0.04 * (voltage - p["Vs"])
    igap = p["Pkgap"] * F * gap_kernel(phi, ka_eval, KA0)
    ileak = p["gl"] * (voltage - p["Vl"])

    chi, dchi = gate(t_state, p, o.residual_r0)
    loading = load_factor(x_state, o)
    recruited = loading * chi
    ct = p["gt"] * SIGMA / (p["wa"] * F)
    cs = p["gs"] * SIGMA / (p["wa"] * F)
    jt = -ct * (ikir + ik)
    js = cs * recruited * igap
    source = epsilon * (kbath - ko)
    lam = o.lambda_s_per_s / 1000.0
    d_voltage = -(ikir + ik + ileak + igap) / p["Cm"]

    if o.coordinates == "G":
        d_t = jt + lam * s_state
        d_s = -js - lam * s_state
        d_fourth = source + beta * lam * s_state
    else:
        d_t = jt + lam * s_state
        d_s = -js - lam * s_state
        d_fourth = source - beta * js

    d_x = d_t + d_s
    d_ko = source - beta * jt
    d_y = source - beta * js
    d_gate = dchi * d_t
    return {
        "V": voltage,
        "T": t_state,
        "S": s_state,
        "G": g_state,
        "Y": y_state,
        "X": x_state,
        "Ka": ka,
        "Ko": ko,
        "EK": ek,
        "Kbath": kbath,
        "IKir": ikir,
        "IK": ik,
        "Igap": igap,
        "Ileak": ileak,
        "gate": chi,
        "gate_deriv": dchi,
        "loading": loading,
        "R": recruited,
        "Jt": jt,
        "Js": js,
        "source": source,
        "beta": beta,
        "dV": d_voltage,
        "dT": d_t,
        "dS": d_s,
        "d4": d_fourth,
        "dX": d_x,
        "dKo": d_ko,
        "dY": d_y,
        "dgate": d_gate,
        "physical": float(physical),
    }


def rhs(t: float, state: np.ndarray, p: Mapping[str, Any]) -> np.ndarray:
    c = components(state, t, p)
    return np.array([c["dV"], c["dT"], c["dS"], c["d4"]])


def initial(p: Mapping[str, Any], q: float = 0.0) -> np.ndarray:
    fourth = (p["wa"] / p["wo"]) * q if p["options"].coordinates == "G" else 0.0
    return np.array([-89.0, q, -q, fourth])


def _build_output(y: np.ndarray, t: np.ndarray, p: Mapping[str, Any]) -> dict:
    keys = list(components(y[0], float(t[0]), p))
    details = {key: np.empty(len(t)) for key in keys}
    for index in range(len(t)):
        c = components(y[index], float(t[index]), p)
        for key in keys:
            details[key][index] = c[key]
    details["t_ms"] = t
    details["t_s"] = t / 1000.0
    return {
        "state": y,
        "details": details,
        "params": p,
        "physical": bool(np.all(details["physical"] > 0.5)),
    }


def simulate_variant(
    row: Mapping[str, Any],
    options: VariantModelOptions | None = None,
    current_na: int | None = None,
    experiment: str | None = None,
    dt_ms: float = 25.0,
    q_v0: float = 0.0,
    duration_ms: float | None = None,
) -> dict:
    o = options or options_from_row(row)
    p = row_params(row, experiment, current_na, o)
    duration = PROTOCOL_MS[p["experiment"]][3] if duration_ms is None else duration_ms
    t = np.arange(0.0, float(duration) + 0.5 * dt_ms, dt_ms)
    t = t[t <= duration]
    if not len(t) or t[-1] < duration:
        t = np.r_[t, float(duration)]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        y = odeint(
            lambda yy, tt: rhs(tt, yy, p),
            initial(p, q_v0),
            t,
            rtol=1e-7,
            atol=1e-9,
            mxstep=5000,
            hmax=max(20.0, 20.0 * dt_ms),
        )
    if not np.isfinite(y).all():
        raise RuntimeError("non-finite ODE solution")
    if np.nanmax(np.abs(y[:, 1:])) > 1e5 or np.nanmin(y[:, 0]) < -250 or np.nanmax(y[:, 0]) > 150:
        raise RuntimeError("state safety boundary exceeded")
    return _build_output(y, t, p)


def simulate_variant_safe(
    row: Mapping[str, Any],
    options: VariantModelOptions | None = None,
    current_na: int | None = None,
    experiment: str | None = None,
    dt_ms: float = 25.0,
    q_v0: float = 0.0,
    duration_ms: float | None = None,
    max_nfev: int = 50000,
    method: str = "DOP853",
) -> dict:
    o = options or options_from_row(row)
    p = row_params(row, experiment, current_na, o)
    duration = PROTOCOL_MS[p["experiment"]][3] if duration_ms is None else duration_ms
    t = np.arange(0.0, float(duration) + 0.5 * dt_ms, dt_ms)
    t = t[t <= duration]
    if not len(t) or t[-1] < duration:
        t = np.r_[t, float(duration)]
    counter = {"n": 0}

    def bounded_rhs(tt: float, yy: np.ndarray) -> np.ndarray:
        counter["n"] += 1
        if counter["n"] > int(max_nfev):
            raise RuntimeError("RHS evaluation budget exceeded")
        if (
            not np.isfinite(yy).all()
            or np.nanmax(np.abs(yy[1:])) > 1e5
            or yy[0] < -250
            or yy[0] > 150
        ):
            raise RuntimeError("state safety boundary exceeded")
        c = components(yy, tt, p)
        if c["Ka"] <= 1e-6 or c["Ko"] <= 1e-6:
            raise RuntimeError("nonpositive concentration boundary")
        return np.array([c["dV"], c["dT"], c["dS"], c["d4"]])

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sol = solve_ivp(
            bounded_rhs,
            (0.0, float(duration)),
            initial(p, q_v0),
            method=method,
            t_eval=t,
            rtol=1e-6,
            atol=1e-8,
            max_step=max(5.0, min(50.0, 5.0 * dt_ms)),
        )
    if not sol.success or sol.y.shape[1] != len(t):
        raise RuntimeError(f"safe integrator failed: {sol.message}")
    output = _build_output(sol.y.T, t, p)
    output["nfev"] = counter["n"]
    return output


def jacobian(fun, x: np.ndarray, relative_step: float = 1e-6) -> np.ndarray:
    x = np.asarray(x, float)
    f = np.asarray(fun(x))
    result = np.empty((len(f), len(x)))
    for column in range(len(x)):
        h = relative_step * max(1.0, abs(x[column]))
        upper = x.copy()
        lower = x.copy()
        upper[column] += h
        lower[column] -= h
        result[:, column] = (fun(upper) - fun(lower)) / (2.0 * h)
    return result


def find_equilibrium_variant(
    row: Mapping[str, Any],
    options: VariantModelOptions,
    guess: np.ndarray | None = None,
) -> dict:
    if options.constant_bath_mM is None:
        raise ValueError("constant bath required")
    p = row_params(row, options=options)
    initial_guess = initial(p) if guess is None else np.asarray(guess, float)
    solution = root(lambda y: rhs(0.0, np.asarray(y), p), initial_guess, method="hybr", tol=1e-10)
    c = components(solution.x, 0.0, p)
    residual = float(np.linalg.norm(rhs(0.0, solution.x, p)))
    j = jacobian(lambda y: rhs(0.0, y, p), solution.x)
    eigenvalues = np.linalg.eigvals(j)
    success = bool(solution.success and residual < 1e-7 and c["physical"] > 0.5)
    return {
        "success": success,
        "state": solution.x,
        "components": c,
        "residual_norm": residual,
        "jacobian": j,
        "eigenvalues": eigenvalues,
        "message": str(solution.message),
    }
