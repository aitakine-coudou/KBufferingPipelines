from __future__ import annotations

import math
from typing import Iterable

import numpy as np
import pandas as pd

from .constants import DOMINANCE_LOG10
from .runtime import metric


def current_mechanism(metrics: dict | pd.Series) -> dict:
    m = dict(metrics)
    gate_end = metric(m, "gate_end")
    activation = metric(m, "activation")
    df = metric(m, "DF")
    di = metric(m, "DI")
    return {
        "gate_end": gate_end,
        "activation": activation,
        "D_F": df,
        "D_I": di,
        "strictly_local": bool(np.isfinite(df) and np.isfinite(di) and df > DOMINANCE_LOG10 and di > DOMINANCE_LOG10),
        "strictly_spatial": bool(np.isfinite(df) and np.isfinite(di) and df < -DOMINANCE_LOG10 and di < -DOMINANCE_LOG10),
        "dh_proximal": bool(np.isfinite(df) and np.isfinite(di) and df > 0.0 and di > 0.0),
        "vh_proximal": bool(np.isfinite(df) and np.isfinite(di) and df <= 0.25 and di <= 0.25),
    }


def dh_high_current_retention(metrics: dict | pd.Series, gate_max: float, activation_max: float) -> bool:
    c = current_mechanism(metrics)
    return bool(
        np.isfinite(c["gate_end"])
        and np.isfinite(c["activation"])
        and c["gate_end"] <= gate_max
        and c["activation"] <= activation_max
        and (c["strictly_local"] or c["dh_proximal"])
    )


def vh_low_current_recruitment(metrics: dict | pd.Series, gate_min: float, activation_min: float) -> bool:
    c = current_mechanism(metrics)
    return bool(
        np.isfinite(c["gate_end"])
        and np.isfinite(c["activation"])
        and c["gate_end"] >= gate_min
        and c["activation"] >= activation_min
        and (c["strictly_spatial"] or c["vh_proximal"])
    )


def profile_gate_summary(
    selected_rows: pd.DataFrame,
    phenotype: str,
    dh_challenge_currents: Iterable[int],
    vh_low_currents: Iterable[int],
    dh_gate_max: float,
    dh_activation_max: float,
    vh_gate_min: float,
    vh_activation_min: float,
    mechanism_consistency_min: int,
) -> dict:
    rows = selected_rows.copy()
    rows["target_current_na"] = pd.to_numeric(rows["target_current_na"], errors="coerce").astype("Int64")
    phenotype = str(phenotype).upper()
    dh_count = 0
    vh_count = 0
    mechanism_count = 0
    current_rows = {}
    for _, row in rows.iterrows():
        current = int(row["target_current_na"])
        current_rows[current] = row
        c = current_mechanism(row)
        if phenotype == "DH":
            mechanism_count += int(c["strictly_local"] or c["dh_proximal"])
            if current in set(map(int, dh_challenge_currents)):
                dh_count += int(dh_high_current_retention(row, dh_gate_max, dh_activation_max))
        else:
            mechanism_count += int(c["strictly_spatial"] or c["vh_proximal"])
            if current in set(map(int, vh_low_currents)):
                vh_count += int(vh_low_current_recruitment(row, vh_gate_min, vh_activation_min))
    return {
        "profile_mechanism_consistency_count": int(mechanism_count),
        "profile_mechanism_consistent": bool(mechanism_count >= mechanism_consistency_min),
        "dh_high_current_gate_retention_count": int(dh_count),
        "vh_low_current_gate_recruitment_count": int(vh_count),
        "profile_gate_policy_pass": bool(
            dh_count >= len(set(map(int, dh_challenge_currents)))
            if phenotype == "DH"
            else vh_count >= len(set(map(int, vh_low_currents)))
        ),
    }


def coverage_tier(n_accepted: int) -> str:
    n_accepted = int(n_accepted)
    if n_accepted >= 6:
        return "CORE_6_OF_6"
    if n_accepted == 5:
        return "BROAD_5_OF_6"
    if n_accepted >= 3:
        return "INTERMEDIATE_3_TO_4_OF_6"
    if n_accepted >= 1:
        return "LOCAL_1_TO_2_OF_6"
    return "REJECTED_0_OF_6"
