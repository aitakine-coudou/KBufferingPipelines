from __future__ import annotations

from dataclasses import dataclass
import math
import numpy as np
import pandas as pd
from sklearn.covariance import LedoitWolf

from .config import Stage33Config
from .constants import FEATURE_NAMES
from .io import atomic_to_csv, atomic_write_json, find_file, read_csv


def _vector(frame: pd.DataFrame, features: list[str]) -> np.ndarray:
    return frame[features].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)


def _impute_train(train: np.ndarray, test: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    med = np.nanmedian(train, axis=0)
    med = np.where(np.isfinite(med), med, 0.0)
    train = np.where(np.isfinite(train), train, med)
    test = np.where(np.isfinite(test), test, med)
    return train, test, med


def _loglike(x: np.ndarray, mean: np.ndarray, cov: np.ndarray) -> float:
    delta = x - mean
    sign, logdet = np.linalg.slogdet(cov)
    if sign <= 0:
        logdet = np.linalg.slogdet(cov + np.eye(cov.shape[0]) * 1e-9)[1]
    inv = np.linalg.pinv(cov)
    return float(-0.5 * (delta @ inv @ delta + logdet))


def loo_classifier(features: pd.DataFrame, feature_names: list[str], shared_covariance: bool) -> pd.DataFrame:
    rows = []
    for (condition, current), group in features.groupby(["condition", "current_na"]):
        group = group.loc[group["region"].isin(["DH", "VH"])].copy()
        if group["region"].nunique() != 2:
            continue
        for idx, held in group.iterrows():
            train = group.drop(index=idx)
            x_train = _vector(train, feature_names)
            x_test = _vector(held.to_frame().T, feature_names)
            x_train, x_test, _ = _impute_train(x_train, x_test)
            y = train["region"].astype(str).to_numpy()
            x = x_test[0]
            means = {r: x_train[y == r].mean(axis=0) for r in ["DH", "VH"]}
            if shared_covariance:
                cov_shared = LedoitWolf().fit(x_train).covariance_
                covs = {"DH": cov_shared, "VH": cov_shared}
            else:
                covs = {}
                for r in ["DH", "VH"]:
                    xr = x_train[y == r]
                    covs[r] = LedoitWolf().fit(xr).covariance_ if len(xr) >= 2 else LedoitWolf().fit(x_train).covariance_
            ll = {r: _loglike(x, means[r], covs[r]) for r in ["DH", "VH"]}
            predicted = max(ll, key=ll.get)
            expected = str(held["region"])
            margin = ll[expected] - ll["VH" if expected == "DH" else "DH"]
            rows.append({
                "condition": condition,
                "current_na": int(current),
                "cell_id": held.get("cell_id", held.get("file", idx)),
                "expected_region": expected,
                "predicted_region": predicted,
                "correct": predicted == expected,
                "loglike_DH": ll["DH"],
                "loglike_VH": ll["VH"],
                "expected_margin": margin,
                "absolute_margin": abs(ll["DH"] - ll["VH"]),
                "classifier": "shrinkage_LDA" if shared_covariance else "shrinkage_QDA",
            })
    return pd.DataFrame(rows)


def bootstrap_registry(features: pd.DataFrame, feature_names: list[str], reps: int, seed: int, shared_covariance: bool) -> tuple[pd.DataFrame, dict]:
    rng = np.random.default_rng(seed)
    registry = {}
    summary_rows = []
    for (condition, current), group in features.groupby(["condition", "current_na"]):
        group = group.loc[group["region"].isin(["DH", "VH"])].copy()
        if group["region"].nunique() != 2:
            continue
        bootstrap = []
        for rep in range(reps):
            sampled_parts = []
            for region, rg in group.groupby("region"):
                ids = rg.index.to_numpy()
                chosen = rng.choice(ids, size=len(ids), replace=True)
                sampled_parts.append(rg.loc[chosen])
            sample = pd.concat(sampled_parts)
            x = _vector(sample, feature_names)
            x, _, med = _impute_train(x, x[:1])
            y = sample["region"].astype(str).to_numpy()
            means = {r: x[y == r].mean(axis=0) for r in ["DH", "VH"]}
            if shared_covariance:
                cov = LedoitWolf().fit(x).covariance_
                covs = {"DH": cov, "VH": cov}
            else:
                covs = {r: LedoitWolf().fit(x[y == r]).covariance_ for r in ["DH", "VH"]}
            bootstrap.append({"means": means, "covs": covs, "median": med})
        key = (str(condition).upper(), int(current), "LDA" if shared_covariance else "QDA")
        registry[key] = bootstrap
        summary_rows.append({"condition": condition, "current_na": int(current), "classifier": key[2], "bootstrap_reps": reps, "n_DH": int(group.region.eq("DH").sum()), "n_VH": int(group.region.eq("VH").sum())})
    return pd.DataFrame(summary_rows), registry


def calibrate_classifier(cfg: Stage33Config) -> dict:
    paths = cfg.ensure_dirs()
    path = find_file(cfg.stage2, ["complete_kpump_features_by_cell_sweep.csv"])
    features = read_csv(path)
    features["condition"] = features["condition"].astype(str).str.upper().replace({"MFA_BA": "BARIUM", "MFA+BA": "BARIUM"})
    features["current_na"] = pd.to_numeric(features["current_na"], errors="raise").astype(int)
    feature_names = [f for f in cfg.feature_names if f in features]
    if len(feature_names) != len(cfg.feature_names):
        raise RuntimeError(f"Classifier feature table missing: {sorted(set(cfg.feature_names)-set(feature_names))}")
    ldas = loo_classifier(features, feature_names, True)
    qdas = loo_classifier(features, feature_names, False)
    loo = pd.concat([ldas, qdas], ignore_index=True)
    thresholds = []
    for (condition, current, classifier), group in loo.groupby(["condition", "current_na", "classifier"]):
        correct = group.loc[group["correct"], "absolute_margin"]
        threshold = float(correct.quantile(cfg.classifier_abstain_quantile)) if len(correct) else np.inf
        thresholds.append({"condition": condition, "current_na": int(current), "classifier": classifier, "abstain_margin_threshold": threshold, "loo_accuracy": float(group.correct.mean()), "n_cells": len(group)})
    threshold_df = pd.DataFrame(thresholds)
    atomic_to_csv(loo, paths["tables"] / "stage33_experimental_classifier_LOO.csv")
    atomic_to_csv(threshold_df, paths["tables"] / "stage33_experimental_classifier_thresholds.csv")
    lda_summary, lda_registry = bootstrap_registry(features, feature_names, cfg.classifier_bootstrap_reps, cfg.random_seed, True)
    qda_summary, qda_registry = bootstrap_registry(features, feature_names, cfg.classifier_bootstrap_reps, cfg.random_seed + 1, False)
    import pickle
    with open(paths["tables"] / "stage33_experimental_classifier_bootstrap.pkl", "wb") as handle:
        pickle.dump({"LDA": lda_registry, "QDA": qda_registry, "feature_names": feature_names}, handle)
    atomic_to_csv(pd.concat([lda_summary, qda_summary]), paths["tables"] / "stage33_experimental_classifier_bootstrap_summary.csv")
    summary = {
        "stage": "experimental_classifier_calibration",
        "feature_names": feature_names,
        "n_LOO_rows": int(len(loo)),
        "LDA_accuracy": float(ldas.correct.mean()) if len(ldas) else np.nan,
        "QDA_accuracy": float(qdas.correct.mean()) if len(qdas) else np.nan,
        "bootstrap_reps": cfg.classifier_bootstrap_reps,
    }
    atomic_write_json(summary, cfg.out / "stage33_classifier_summary.json")
    return summary


def classify_feature_vector_from_bootstrap(
    vector: np.ndarray,
    condition: str,
    current_na: int,
    expected_region: str,
    registry_payload: dict,
    classifier: str = "LDA",
) -> dict:
    classifier = classifier.upper()
    key = (str(condition).upper(), int(current_na), classifier)
    draws = registry_payload[classifier].get(key, [])
    if not draws:
        return {
            "bootstrap_expected_region_probability": np.nan,
            "bootstrap_margin_median": np.nan,
            "bootstrap_margin_q05": np.nan,
            "bootstrap_draws": 0,
        }
    expected_region = str(expected_region).upper()
    other = "VH" if expected_region == "DH" else "DH"
    margins = []
    for draw in draws:
        x = np.asarray(vector, dtype=float)
        med = np.asarray(draw["median"], dtype=float)
        x = np.where(np.isfinite(x), x, med)
        ll_expected = _loglike(x, np.asarray(draw["means"][expected_region]), np.asarray(draw["covs"][expected_region]))
        ll_other = _loglike(x, np.asarray(draw["means"][other]), np.asarray(draw["covs"][other]))
        margins.append(ll_expected - ll_other)
    margins = np.asarray(margins)
    return {
        "bootstrap_expected_region_probability": float(np.mean(margins > 0)),
        "bootstrap_margin_median": float(np.median(margins)),
        "bootstrap_margin_q05": float(np.quantile(margins, 0.05)),
        "bootstrap_draws": int(len(margins)),
    }
