#!/usr/bin/env python3
"""Reconcile DAT physiology with PXP historical calibration and aggregate trials.

Raw source order: DAT > existing PXP raw.
Calibrated source order: historical equation applied to DAT > stored PXP K.
One valid trial is sufficient. 100 Hz is retained in a separate sensitivity
file and excluded from primary K/robustness inputs.
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import sys

# Shared admission contract in the complementary base engine.
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src"))
from kbuffer_full.ingress import admit_rows, authority, parse_flags, validate_manifest
from typing import Any

import numpy as np
import pandas as pd

VERSION = "2026-09-02-source-reconciliation-v2"
PRIMARY = ["2.5Hz_40s", "5Hz_20s", "10Hz_10s", "10Hz_30s"]
# Legacy Domain labels are retained so the existing `kbuffer analyze` command
# remains compatible. ClarifiedDomain records the scientifically explicit name.
DOMAINS = {"raw": "VoltagePXP", "cal": "ExactHistoricalK"}
CLARIFIED = {"raw": "RawVoltage_Reconciled", "cal": "HistoricalCalibratedK_Reconciled"}


def normalize(d: pd.DataFrame) -> pd.DataFrame:
    if d.empty:
        return d.copy()
    x = d.copy()
    x["DateCode"] = x["DateCode"].astype(str).str.replace(r"\.0$", "", regex=True)
    x["ZT"] = pd.to_numeric(x["ZT"], errors="coerce").astype("Int64")
    if "Repeat" in x.columns:
        x["Repeat"] = pd.to_numeric(x["Repeat"], errors="coerce").astype("Int64")
    if "ProtocolID" in x:
        x["ProtocolID"] = x.ProtocolID.replace({"2_5Hz_40s": "2.5Hz_40s", "2.5Hz40s": "2.5Hz_40s"})
    return parse_flags(x, ["ExtensionUsable", "StrictEvokedSelected"])


def calibration_eligible(d: pd.DataFrame) -> pd.Series:
    """An equation/stored-wave label is not validated concentration evidence."""
    calibrated = d.Domain.isin(["ExactHistoricalK", "HistoricalCalibratedK_DAT"])
    valid = d.get("CalibrationValid", pd.Series(pd.NA, index=d.index, dtype="boolean")).eq(True).fillna(False)
    status = d.get("CalibrationValidationStatus", pd.Series("UNKNOWN", index=d.index)).eq("VALIDATED")
    return ~calibrated | (valid & status)


def source_channel_eligible(d: pd.DataFrame) -> pd.Series:
    """DAT channel identity must be proven; missing evidence is never True."""
    source=d.get("SourceType",d.get("SelectedSourceTypes",pd.Series("",index=d.index))).fillna("").astype(str)
    dat=source.str.contains(r"(?:^|;)DAT_(?:RAW|PLUS_HISTORICAL_CALIBRATION)(?:;|$)",regex=True)
    validated=d.get("SourceChannelValidated",pd.Series(pd.NA,index=d.index,dtype="boolean")).eq(True).fillna(False)
    return ~dat | validated


def measurement_eligible(d: pd.DataFrame) -> pd.Series:
    """Required primary EF landmarks, without changing their operational thresholds."""
    good = d.ExtensionUsable.eq(True).fillna(False) & calibration_eligible(d) & source_channel_eligible(d)
    if "StrictEvokedSelected" in d:
        good &= d.StrictEvokedSelected.eq(True).fillna(False)
    if "ExtractionStatus" in d:
        good &= d.ExtractionStatus.eq("SUCCESS")
    for name in ("PeakAmplitude", "RiseTime_25_75_s", "DecayTime_75_25_s", "EF_AccumulationOverClearance"):
        values = pd.to_numeric(d.get(name, pd.Series(np.nan, index=d.index)), errors="coerce")
        good &= np.isfinite(values) & values.gt(0)
    return good


def choose_candidates(candidates: pd.DataFrame, source_order: list[str], target_domain: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    if candidates.empty:
        return candidates.copy(), pd.DataFrame()
    d = admit_rows(normalize(candidates), source="SourceType")
    permitted_domains = {"VoltagePXP": {"VoltagePXP", "RawVoltage_DAT"},
                         "ExactHistoricalK": {"ExactHistoricalK", "HistoricalCalibratedK_DAT"}}
    expected_units = "V" if target_domain == "VoltagePXP" else "mM"
    if target_domain not in permitted_domains or not d.Domain.isin(permitted_domains[target_domain]).all():
        raise ValueError("Source candidate domain conflicts with target domain")
    if "Units" not in d or not d.Units.eq(expected_units).all():
        raise ValueError("Source candidate units conflict with target domain")
    if not d.SourceType.isin(source_order).all():
        raise ValueError("Source candidate is not in the implemented ranking contract")
    rank = {s: i for i, s in enumerate(source_order)}
    d["SourceRank"] = d["SourceType"].map(rank).fillna(99).astype(int)
    d["CandidateUsable"] = (
        d.ExtractionStatus.astype(str).eq("SUCCESS")
        & d.ExtensionUsable.fillna(False)
        & d.StrictEvokedSelected.fillna(False)
        & calibration_eligible(d)
        & source_channel_eligible(d)
    )
    keys = ["Condition", "ZT", "DateCode", "AnimalID", "Region", "ProtocolID", "Repeat"]
    selected, audit = [], []
    for key, g in d.groupby(keys, dropna=False):
        gu = g[g.CandidateUsable].sort_values(["SourceRank"])
        chosen = gu.iloc[0] if len(gu) else g.sort_values(["SourceRank"]).iloc[0]
        r = chosen.to_dict()
        r["CalibrationAdmissionReason"] = "VALIDATED_OR_VOLTAGE" if bool(calibration_eligible(g.loc[[chosen.name]]).iloc[0]) else "CALIBRATION_NOT_VALIDATED"
        r["SourceChannelAdmissionReason"] = "VERIFIED_OR_NON_DAT" if bool(source_channel_eligible(pd.DataFrame([chosen])).iloc[0]) else "DAT_CHANNEL_NOT_VALIDATED"
        if not bool(chosen.CandidateUsable):
            # Preserve numerical/source evidence, but never let an unavailable
            # candidate contribute through the historical usability columns.
            r["StrictEvokedSelected"] = False
            r["ExtensionUsable"] = False
            r["PrimaryKUsable"] = False
        r["OriginalDomain"] = r.get("Domain"); r["Domain"] = target_domain
        r["SourceSelectionStatus"] = "USABLE_SELECTED" if bool(chosen.CandidateUsable) else "NO_USABLE_CANDIDATE"
        r["SourceCandidates"] = ";".join(f"{a}:{b}" for a,b in zip(g.SourceType.astype(str), g.CandidateUsable.astype(str)))
        selected.append(r)
        audit.append(dict(zip(keys, key)) | {
            "TargetDomain": target_domain, "SelectedSourceType": chosen.SourceType,
            "SelectedSourceRank": int(chosen.SourceRank), "SelectedUsable": bool(chosen.CandidateUsable),
            "CandidateCount": len(g), "Candidates": r["SourceCandidates"],
            "CalibrationAdmissionReason": r["CalibrationAdmissionReason"],
            "SourceChannelAdmissionReason": r["SourceChannelAdmissionReason"],
        })
    return pd.DataFrame(selected), pd.DataFrame(audit)


def unvalidated_concentration_audit(candidates: pd.DataFrame) -> pd.DataFrame:
    """Keep historical numeric claims outside validated concentration outputs."""
    audit = candidates.loc[~calibration_eligible(candidates) | ~source_channel_eligible(candidates)].copy()
    audit["ReportedDomain"] = audit.Domain
    audit["ReportedUnits"] = audit.Units
    audit["Domain"] = "UnvalidatedHistoricalKCandidate"
    audit["Units"] = "UNVALIDATED"
    audit["MeasurementStatus"] = "UNVALIDATED_CANDIDATE"
    audit["CandidateDisposition"] = "EXCLUDED_FROM_PRIMARY_UNVALIDATED_SOURCE_OR_CALIBRATION"
    for name in ("StrictEvokedSelected", "ExtensionUsable", "PrimaryKUsable"):
        if name in audit:
            audit["Reported" + name] = audit[name]
        audit[name] = False
    return audit


def aggregate(trace: pd.DataFrame) -> pd.DataFrame:
    trace = admit_rows(normalize(trace))
    d = trace[
        trace.ProtocolID.isin(PRIMARY)
        & trace.ExtensionUsable.fillna(False)
        & trace.StrictEvokedSelected.fillna(False)
        & calibration_eligible(trace)
        & source_channel_eligible(trace)
    ].copy()
    numeric = [
        "PeakAmplitude", "AccumulationRate_25_75", "ClearanceRate_75_25",
        "EF_AccumulationOverClearance", "LogEF_AccumulationOverClearance",
        "EBF_AccumulationDominance", "RiseTime_25_75_s", "DecayTime_75_25_s",
        "T1e_Direct_s", "T50_Direct_s", "TauDecay_s", "TauFit_R2",
        "BuskilaClearanceRate_90_10", "BuskilaAccumulationRate_10_90",
        "PeakOverTau_ClearanceRate", "PositiveExposure", "PositiveExposurePerPeak_s",
        "UndershootMagnitude", "UndershootPerPeak",
    ]
    keys = ["Condition", "ZT", "DateCode", "AnimalID", "Region", "ProtocolID",
            "ProtocolFamily", "FrequencyHz", "StimDuration_s", "NominalPulses", "Domain", "Units"]
    rows = []
    for key, g in d.groupby(keys, dropna=False):
        r = dict(zip(keys, key)); reps = sorted(set(pd.to_numeric(g.Repeat, errors="coerce").dropna().astype(int)))
        r.update({
            "TechnicalRepeatCount": len(g), "RepeatIDs": ";".join(map(str, reps)),
            "RepeatabilityEligible": len(g) >= 2, "SingleTrialAnimalProtocol": len(g) == 1,
            "ExtensionUsable": True, "PrimaryKUsable": True,
            "SelectedSourceTypes": ";".join(sorted(set(g.SourceType.astype(str)))),
            "CalibrationValid": True if key[-2] == "ExactHistoricalK" else pd.NA,
            "CalibrationValidationStatus": "VALIDATED" if key[-2] == "ExactHistoricalK" else "NOT_APPLICABLE",
            "SourceChannelValidated": True if g.SourceType.astype(str).str.startswith("DAT_").any() else pd.NA,
        })
        for name in ("RecordingLayer", "CalibrationSourceFile", "CalibrationProvenance", "CalibrationExpression", "CalibrationValidationReason"):
            if name in g:
                r[name] = ";".join(sorted(set(g[name].dropna().astype(str))))
        for c in numeric:
            if c not in g: r[c] = np.nan; continue
            vals = pd.to_numeric(g[c], errors="coerce").dropna().to_numpy(float)
            if not len(vals): r[c] = np.nan
            elif c == "EF_AccumulationOverClearance":
                vals = vals[vals > 0]; r[c] = float(np.exp(np.mean(np.log(vals)))) if len(vals) else np.nan
            elif c == "LogEF_AccumulationOverClearance": r[c] = float(np.mean(vals))
            else: r[c] = float(np.mean(vals))
        r["K_AUC_Fixed_Positive_per_Peak_s"] = r.get("PositiveExposurePerPeak_s")
        rows.append(r)
    out = pd.DataFrame(rows) if rows else pd.DataFrame(columns=keys + numeric + ["TechnicalRepeatCount", "ExtensionUsable", "PrimaryKUsable", "CalibrationValid", "CalibrationValidationStatus", "Peak_RelativeTo2p5Hz"])
    if len(out):
        out["Peak_RelativeTo2p5Hz"] = np.nan
        for (domain, animal, region), g in out.groupby(["Domain", "AnimalID", "Region"]):
            b = g.loc[g.ProtocolID == "2.5Hz_40s", "PeakAmplitude"]
            if len(b) and np.isfinite(b.iloc[0]) and b.iloc[0] > 0:
                out.loc[g.index, "Peak_RelativeTo2p5Hz"] = pd.to_numeric(g.PeakAmplitude, errors="coerce") / float(b.iloc[0])
    return out


def coverage(protocol: pd.DataFrame, manifest: pd.DataFrame) -> pd.DataFrame:
    manifest = validate_manifest(manifest)
    protocol = admit_rows(protocol, kind="protocol", manifest=manifest)
    policy = authority().set_index("AnimalID")
    for _, r in protocol.iterrows():
        if r.Region not in policy.loc[r.AnimalID, "ExpectedRegions"].split(";"):
            raise ValueError(f"Unexpected region {r.Region} for {r.AnimalID}")
    accepted = protocol.loc[measurement_eligible(protocol) & protocol.ProtocolID.isin(PRIMARY)]
    rows=[]
    for _, mr in manifest[manifest.Include].iterrows():
        regions = policy.loc[mr.AnimalID, "ExpectedRegions"].split(";")
        for domain in DOMAINS.values():
            for region in regions:
                q = accepted[(accepted.AnimalID == mr.AnimalID) & (accepted.Domain == domain) & (accepted.Region == region)]
                present = sorted(set(q.ProtocolID))
                missing = [p for p in PRIMARY if p not in present]
                load = pd.to_numeric(q.get("Peak_RelativeTo2p5Hz", pd.Series(np.nan, index=q.index)), errors="coerce")
                ef = pd.to_numeric(q.get("EF_AccumulationOverClearance", pd.Series(np.nan, index=q.index)), errors="coerce")
                valid_load = np.isfinite(load) & load.gt(0) & np.isfinite(ef) & ef.gt(0)
                # Match the established slope fitter: >=3 distinct protocol
                # points, with >=2 distinct observed loads for a defined slope.
                estimable = q.loc[valid_load, "ProtocolID"].nunique() >= 3 and load.loc[valid_load].nunique() >= 2
                slope_status = ("ESTIMABLE" if estimable else "NOT_ESTIMABLE_MISSING_2P5_NORMALIZER" if "2.5Hz_40s" not in present else "NOT_ESTIMABLE_INSUFFICIENT_DISTINCT_VALID_LOADS")
                rows.append({
                    "Condition": mr.Condition, "ZT": int(mr.ZT), "DateCode": str(mr.DateCode),
                    "AnimalID": mr.AnimalID, "Region": region, "Domain": domain,
                    "ProtocolsAvailable": ";".join(present), "NPrimaryProtocols": len(present),
                    "MissingPrimaryProtocols": ";".join(missing),
                    "Primary10Hz30Available": "10Hz_30s" in present,
                    "RobustnessEligible": len(present) >= 3,
                    "RobustnessMinimum": 3,
                    "SlopeEstimable": estimable, "SlopeStatus": slope_status,
                })
    return pd.DataFrame(rows)


def main() -> int:
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--manifest",type=Path,required=True)
    ap.add_argument("--pxp-extracted",type=Path,required=True,help="Existing kbuffer 01_extracted directory")
    ap.add_argument("--dat-traces",type=Path,required=True)
    ap.add_argument("--calibrated-dat-traces",type=Path,required=True)
    ap.add_argument("--output",type=Path,required=True)
    args=ap.parse_args();args.output.mkdir(parents=True,exist_ok=True)
    manifest=validate_manifest(pd.read_csv(args.manifest,dtype={"DateCode":str}))
    included=set(manifest.loc[manifest.Include.fillna(False),"AnimalID"].astype(str))
    pxp=normalize(pd.read_csv(args.pxp_extracted/"all_trace_features.csv",dtype={"DateCode":str}))
    pxp=admit_rows(pxp, manifest=manifest)
    # Acquirer-confirmed interrupted trial: it must not re-enter through a PXP
    # fallback when the DAT candidate is correctly excluded.
    for _c in ["ManualQCAction", "ManualQCReason"]:
        if _c not in pxp.columns: pxp[_c] = ""
        pxp[_c] = pxp[_c].astype("string")
    interrupted=(pxp.Condition.eq("Epileptic")&(pxp.ZT==8)&pxp.DateCode.eq("240515")&pxp.Region.eq("DH")&pxp.ProtocolID.eq("10Hz_30s")&(pxp.Repeat==2))
    pxp.loc[interrupted,["ExtensionUsable","StrictEvokedSelected"]]=False
    pxp.loc[interrupted,"ManualQCAction"]="EXCLUDE_TRIAL"
    pxp.loc[interrupted,"ManualQCReason"]="Acquirer-confirmed sensor interruption/malformation; repeat 1 is sufficient"
    dat=normalize(pd.read_csv(args.dat_traces,dtype={"DateCode":str})) if args.dat_traces.exists() else pd.DataFrame()
    caldat=normalize(pd.read_csv(args.calibrated_dat_traces,dtype={"DateCode":str})) if args.calibrated_dat_traces.exists() and args.calibrated_dat_traces.stat().st_size else pd.DataFrame()

    dat=admit_rows(dat, manifest=manifest)
    caldat=admit_rows(caldat, manifest=manifest)

    raw_candidates=[]
    if len(dat):
        a=dat.copy();a["SourceType"]="DAT_RAW";raw_candidates.append(a)
    vp=pxp[pxp.Domain.astype(str).eq("VoltagePXP")].copy();vp["SourceType"]="PXP_RAW_FALLBACK";raw_candidates.append(vp)
    raw,raw_audit=choose_candidates(pd.concat(raw_candidates,ignore_index=True,sort=False),["DAT_RAW","ABF_RAW","PXP_RAW_FALLBACK"],DOMAINS["raw"])

    cal_candidates=[]
    if len(caldat):
        c=caldat.copy();c["SourceType"]="DAT_PLUS_HISTORICAL_CALIBRATION";cal_candidates.append(c)
    kp=pxp[pxp.Domain.astype(str).eq("ExactHistoricalK")].copy();kp["SourceType"]="PXP_STORED_HISTORICAL_K";cal_candidates.append(kp)
    cal_candidates=pd.concat(cal_candidates,ignore_index=True,sort=False)
    cal,cal_audit=choose_candidates(cal_candidates,["DAT_PLUS_HISTORICAL_CALIBRATION","PXP_STORED_HISTORICAL_K"],DOMAINS["cal"])
    unvalidated=unvalidated_concentration_audit(cal_candidates)
    unvalidated.to_csv(args.output/"unvalidated_concentration_candidate_audit.csv",index=False)
    # Selection/ranking remains audited above; unknown physical calibration is
    # never exported as a primary mM observation, even with usability=False.
    cal=cal.loc[calibration_eligible(cal) & source_channel_eligible(cal)].copy()

    raw["ClarifiedDomain"]=CLARIFIED["raw"]
    cal["ClarifiedDomain"]=CLARIFIED["cal"]
    selected=pd.concat([raw,cal],ignore_index=True,sort=False)
    selected["Use100HzInPrimaryK"]=False
    selected["PrimaryKUsable"]=selected.ProtocolID.isin(PRIMARY)&selected.ExtensionUsable.fillna(False)
    # 100 Hz remains available for a separate audit/sensitivity table only.
    pxp[pxp.ProtocolID.eq("100Hz_1s") & calibration_eligible(pxp)].to_csv(args.output/"K_100Hz_conditioning_sensitivity_trace_features.csv",index=False)
    selected=selected[selected.ProtocolID.isin(PRIMARY)].copy()
    selected.to_csv(args.output/"all_trace_features.csv",index=False)
    protocol=aggregate(selected);protocol.to_csv(args.output/"all_protocol_features.csv",index=False)
    raw[raw.ProtocolID.isin(PRIMARY)].to_csv(args.output/"RawVoltage_Reconciled_trace_features.csv",index=False)
    cal[cal.ProtocolID.isin(PRIMARY)].to_csv(args.output/"HistoricalCalibratedK_Reconciled_trace_features.csv",index=False)
    protocol[protocol.Domain.eq(DOMAINS['raw'])].to_csv(args.output/"RawVoltage_Reconciled_protocol_features.csv",index=False)
    protocol[protocol.Domain.eq(DOMAINS['cal'])].to_csv(args.output/"HistoricalCalibratedK_Reconciled_protocol_features.csv",index=False)
    pd.concat([raw_audit,cal_audit],ignore_index=True).to_csv(args.output/"source_selection_audit.csv",index=False)
    cov=coverage(protocol,manifest);cov.to_csv(args.output/"protocol_coverage_and_robustness_eligibility.csv",index=False)
    gaps=cov[(~cov.Primary10Hz30Available)|((cov.Domain==DOMAINS['raw'])&(cov.NPrimaryProtocols<3))]
    gaps.to_csv(args.output/"blocking_or_major_source_gaps.csv",index=False)
    smooth=selected[selected.DateCode.isin(["230925","250505","250506"])].copy()
    cols=[c for c in ["Condition","ZT","DateCode","AnimalID","Region","ProtocolID","Repeat","Domain","SourceType","SmoothingStabilityPassed","SmoothingPeakRelativeDifference","SmoothingAbsDeltaLogEF"] if c in smooth]
    smooth[cols].to_csv(args.output/"smoothing_stability_audit.csv",index=False)
    summary={"Version":VERSION,"IncludedAnimals":len(included),"SelectedTraceRows":len(selected),"ProtocolRows":len(protocol),"Domains":sorted(protocol.Domain.unique()),"OneTrialAllowed":True,"PrimaryProtocols":PRIMARY,"PrimaryUses100Hz":False,"MajorRawGaps":int(len(gaps)),"UnvalidatedConcentrationCandidates":len(unvalidated),"UnvalidatedConcentrationAudit":"unvalidated_concentration_candidate_audit.csv"}
    (args.output/"EXTRACTION_SUMMARY.json").write_text(json.dumps(summary,indent=2),encoding="utf-8")
    print(json.dumps(summary,indent=2));return 0

if __name__=="__main__":raise SystemExit(main())
