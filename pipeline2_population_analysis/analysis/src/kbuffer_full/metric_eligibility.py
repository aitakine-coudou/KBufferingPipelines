"""Scoped ZT3 metric admission without changing waveform calculations.

Missing evidence stays UNKNOWN. Values are retained for audit even when not
eligible. Fit convergence and crossing evidence must come from the producer or
an instrumented execution, not from the existence of a finite scalar.
"""
from __future__ import annotations

import math
import numpy as np
import pandas as pd

from .ingress import strict_bool
from .local_trace import PipelineConfig

KEYS = ["Condition", "ZT", "DateCode", "AnimalID", "Region", "ProtocolID", "Repeat", "Domain"]
METRICS = ["PeakAmplitude", "RiseTime_25_75_s", "DecayTime_75_25_s",
           "AccumulationRate_25_75", "ClearanceRate_75_25", "EF_AccumulationOverClearance",
           "LogEF_AccumulationOverClearance", "T1e_Direct_s", "TauDecay_s",
           "PositiveExposure", "PositiveExposurePerPeak_s", "UndershootPresence",
           "UndershootMagnitude", "UndershootPerPeak"]


def _number(row, name):
    try:
        value = float(row.get(name, np.nan))
        return value if np.isfinite(value) else np.nan
    except (TypeError, ValueError):
        return np.nan


def _flag(row, name):
    value = row.get(name, pd.NA)
    if pd.isna(value) or (isinstance(value, str) and not value.strip()):
        return None
    return strict_bool(value, field=name)


def metric_eligibility(trace: pd.DataFrame, *, analysis_domain='VoltagePXP', allowed_zts=(3,)) -> pd.DataFrame:
    """Return one auditable eligibility record per trace and metric.

    VoltagePXP/V remains the default. The explicit HistoricalAppliedK/hKU mode
    requires a supported transformation and source identity, and rejects any
    claim of physical calibration. It uses exactly the same metric rules.
    Existing thresholds come from PipelineConfig: SNR >= 5, tau R² >= .8,
    at least 8 fit points, and the complete offset + 120 s fixed AUC window.
    """
    missing = set(KEYS) - set(trace)
    if missing:
        raise ValueError(f"Missing trace identity: {sorted(missing)}")
    if trace.duplicated(KEYS).any():
        raise ValueError("duplicate trace identity")
    if not allowed_zts or not set(allowed_zts) <= {3, 8, 15}:
        raise ValueError("Explicit supported ZT scope required before metric admission")
    if not pd.to_numeric(trace.ZT, errors="coerce").isin(allowed_zts).all():
        raise ValueError("ZT3 scope required before metric admission" if tuple(allowed_zts) == (3,) else "Trace outside explicit ZT scope")
    expected_units={'VoltagePXP':'V','HistoricalAppliedK':'hKU'}.get(analysis_domain)
    if expected_units is None or not trace.Domain.eq(analysis_domain).all() or "Units" not in trace or not trace.Units.eq(expected_units).all():
        raise ValueError("Domain/Units must be VoltagePXP/V; concentration has a separate admission contract")
    if analysis_domain=='HistoricalAppliedK':
        for field in ['HistoricalTransformationReproduced','DerivedTransformationVerified','SourceIdentityVerified','PhysicalCalibrationValidated','CalibrationValid']:
            if field not in trace:raise ValueError('Historical analysis requires '+field)
            parsed=[strict_bool(v,field=field) for v in trace[field]]
            if field in {'PhysicalCalibrationValidated','CalibrationValid'} and any(parsed):
                raise ValueError('Historical analysis cannot certify physical calibration')
        for field in ['CalibrationValidated','PhysicalAdmission']:
            if field in trace and any(strict_bool(v,field=field,optional=True) is True for v in trace[field]):
                raise ValueError('Historical analysis cannot assert '+field)
    cfg = PipelineConfig(root_dir=".")
    output = []
    for row in trace.to_dict("records"):
        flags = set(str(row.get("AutomatedQCFlags", "")).split(";"))
        # Parse every optional evidence flag strictly before making decisions.
        source = _flag(row, "SourceVerified")
        if analysis_domain=='HistoricalAppliedK':
            source=(_flag(row,'SourceIdentityVerified') is True and
                    (_flag(row,'HistoricalTransformationReproduced') is True or
                     _flag(row,'DerivedTransformationVerified') is True))
        convergence = _flag(row, "TauFitConverged")
        crossing = _flag(row, "T1eCrossingObserved")
        drift = _flag(row, "BaselineDriftCorrected")
        unresolved = _flag(row, "AUC_UnresolvedNegativeEndFlag")
        undershoot = _flag(row, "UndershootPresent")
        n = lambda name: _number(row, name)
        excluded = row.get("ManualQCAction") in {"EXCLUDE", "EXCLUDE_TRIAL"}
        common = (source is True and row.get("ExtractionStatus") == "SUCCESS"
                  and not excluded and n("RawSNR") >= cfg.min_raw_snr
                  and "LOW_RAW_SNR" not in flags)
        common_reason = ("SOURCE_UNKNOWN" if source is None else "SOURCE_NOT_VERIFIED" if not source
                         else "EXTRACTION_FAILED" if row.get("ExtractionStatus") != "SUCCESS"
                         else "MANUAL_EXCLUSION" if excluded
                         else "LOW_OR_UNKNOWN_SNR")
        peak = n("PeakAmplitude") > 0 and n("StimOnset_s") <= n("PeakTime_s") <= n("TraceEnd_s")
        rise = (peak and n("StimOnset_s") <= n("RiseLowTime_25_75_s") < n("RiseHighTime_25_75_s") <= n("PeakTime_s")
                and n("RiseTime_25_75_s") > 0)
        decay = (peak and n("PeakTime_s") <= n("DecayHighTime_25_75_s") < n("DecayLowTime_25_75_s") <= n("TraceEnd_s")
                 and n("DecayTime_75_25_s") > 0)
        rate_r = rise and n("AccumulationRate_25_75") > 0
        rate_c = decay and n("ClearanceRate_75_25") > 0
        ef = (rate_r and rate_c and n("EF_AccumulationOverClearance") > 0
              and np.isclose(n("EF_AccumulationOverClearance"), n("AccumulationRate_25_75") / n("ClearanceRate_75_25"), rtol=1e-8)
              and np.isclose(n("EF_AccumulationOverClearance"), n("DecayTime_75_25_s") / n("RiseTime_25_75_s"), rtol=1e-8))
        dt = 1. / n("SamplingHz") if n("SamplingHz") > 0 else 0.
        full_window = (n("K_AUC_FixedStart_s") == n("StimOnset_s") and
                       n("K_AUC_FixedEnd_s") >= n("StimOffset_s") + cfg.fixed_auc_after_offset_s - dt
                       and n("TraceEnd_s") >= n("K_AUC_FixedEnd_s"))
        baseline = all(np.isfinite(n(c)) for c in ["BaselineValue_sensorV", "BaselineSlope_sensorV_per_s"])
        auc = (baseline and drift is not None and unresolved is False and full_window
               and "AUC_UNRESOLVED_NEGATIVE_END" not in flags and n("PositiveExposure") >= 0)
        auc_reason = ("UNKNOWN_BASELINE_OR_DRIFT_EVIDENCE" if not baseline or drift is None or unresolved is None
                      else "INCOMPLETE_FIXED_WINDOW" if not full_window else "UNRESOLVED_NEGATIVE_END"
                      if unresolved or "AUC_UNRESOLVED_NEGATIVE_END" in flags else "INVALID_EXPOSURE")
        tau = (convergence is True and n("TauFitNPoints") >= 8 and n("TauDecay_s") > 0
               and n("TauFit_R2") >= cfg.min_tau_r2 and n("PeakTime_s") <= n("TauFitStart_s") < n("TauFitEnd_s") <= n("TraceEnd_s")
               and not flags.intersection({"TAU_FIT_FAILED", "TAU_POOR_FIT"}))
        tau_reason = ("UNKNOWN_OPTIMIZER_CONVERGENCE" if convergence is None else "FIT_DID_NOT_CONVERGE"
                      if not convergence else "INSUFFICIENT_OR_UNKNOWN_FIT_POINTS" if not n("TauFitNPoints") >= 8
                      else "POOR_OR_UNKNOWN_FIT_QUALITY" if not n("TauFit_R2") >= cfg.min_tau_r2 or "TAU_POOR_FIT" in flags
                      else "INVALID_FIT_WINDOW_OR_TAU")
        direct = crossing is True and peak and 0 < n("T1e_Direct_s") <= n("TraceEnd_s") - n("PeakTime_s")
        under_observed = (full_window and baseline and unresolved is False and
                          np.isfinite(n("ReturnToBaseline_s")) and n("UndershootThreshold_sensorV") > 0)
        under_detected = (under_observed and undershoot is True and n("UndershootMagnitude") > 0
                          and n("StimOffset_s") <= n("NadirTime_s") <= n("TraceEnd_s"))
        decisions = {
            "PeakAmplitude": (peak, "ELIGIBLE", "INVALID_PEAK"),
            "RiseTime_25_75_s": (rise, "ELIGIBLE", "INVALID_RISE_LANDMARKS"),
            "DecayTime_75_25_s": (decay, "ELIGIBLE", "INVALID_DECAY_LANDMARKS"),
            "AccumulationRate_25_75": (rate_r, "ELIGIBLE", "INVALID_RISE_RATE_OR_LANDMARKS"),
            "ClearanceRate_75_25": (rate_c, "ELIGIBLE", "INVALID_CLEARANCE_RATE_OR_LANDMARKS"),
            "EF_AccumulationOverClearance": (ef, "ELIGIBLE", "INVALID_CORE_LANDMARKS_OR_EF_IDENTITY"),
            "LogEF_AccumulationOverClearance": (ef and np.isclose(n("LogEF_AccumulationOverClearance"), math.log(n("EF_AccumulationOverClearance")) if ef else np.nan), "ELIGIBLE", "INVALID_EF_OR_LOG"),
            "T1e_Direct_s": (direct, "ELIGIBLE", "UNKNOWN_CROSSING_EVIDENCE" if crossing is None else "UNOBSERVED_OR_INVALID_CROSSING"),
            "TauDecay_s": (tau, "ELIGIBLE", tau_reason),
            "PositiveExposure": (auc, "ELIGIBLE", auc_reason),
            "PositiveExposurePerPeak_s": (auc and peak and n("PositiveExposurePerPeak_s") >= 0, "ELIGIBLE", auc_reason),
            "UndershootPresence": (under_detected or (under_observed and undershoot is False), "DETECTED" if undershoot else "NOT_DETECTED", "UNKNOWN_UNDERSHOOT_OBSERVATION"),
            "UndershootMagnitude": (under_detected, "DETECTED", "NOT_DETECTED" if under_observed and undershoot is False else "UNKNOWN_UNDERSHOOT_MAGNITUDE"),
            "UndershootPerPeak": (under_detected and peak and n("UndershootPerPeak") > 0, "DETECTED", "NOT_DETECTED" if under_observed and undershoot is False else "UNKNOWN_UNDERSHOOT_MAGNITUDE"),
        }
        for metric, (valid, accepted_status, reason) in decisions.items():
            eligible = bool(common and valid)
            if not common:
                reason = common_reason
            status = accepted_status if eligible else ("UNKNOWN" if "UNKNOWN" in reason else "NOT_DETECTED" if reason == "NOT_DETECTED" else "INELIGIBLE")
            value = (float(undershoot) if undershoot is not None else np.nan) if metric == "UndershootPresence" else n(metric)
            units = (expected_units if metric in {"PeakAmplitude", "UndershootMagnitude"} else expected_units+"/s" if "Rate_" in metric
                     else expected_units+"*s" if metric == "PositiveExposure" else "s" if metric.endswith("_s") else "dimensionless")
            output.append({**{k: row[k] for k in KEYS}, "Metric": metric, "Value": value,
                           "Eligible": eligible, "EligibilityStatus": status, "Reason": "PASS_EXISTING_METRIC_RULES" if eligible else reason,
                           "Units": units})
    return pd.DataFrame(output)
