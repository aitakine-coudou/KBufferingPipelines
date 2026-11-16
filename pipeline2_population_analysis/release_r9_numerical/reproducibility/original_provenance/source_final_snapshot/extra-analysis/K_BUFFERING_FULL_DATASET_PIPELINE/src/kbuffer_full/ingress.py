"""October 13 identity/Boolean admission contracts; no scientific calculations."""
from __future__ import annotations

from numbers import Real
from pathlib import Path

import pandas as pd
from pandas.api.types import is_bool

AUTHORITY = Path(__file__).resolve().parents[4] / "updated_handover/KABEER_RESOLVED_DATA_LEDGER_2026-10-13.csv"
KEYS = ["Condition", "ZT", "DateCode", "AnimalID"]
EXCLUDED = {"Control_ZT3_250401", "Epileptic_ZT8_240515"}
EXPECTED_COUNTS = {("Control", 3): 7, ("Control", 8): 8, ("Control", 15): 6,
                   ("Epileptic", 3): 6, ("Epileptic", 8): 8, ("Epileptic", 15): 10}
DOMAINS = {"VoltagePXP", "ExactHistoricalK", "RawVoltage_DAT", "HistoricalCalibratedK_DAT", "HistoricalAppliedK"}
FLAGS = {"Include", "FinalPrimaryInclude", "TraceUsable", "StrictEvokedSelected", "ExtensionUsable",
         "PrimaryKUsable", "PrimaryUsableAutomated", "CalibrationValid", "CalibrationValidated",
         "Primary10Hz30Available", "RobustnessEligible", "SmoothingStabilityPassed",
         "RepeatabilityEligible", "SingleTrialAnimalProtocol", "Use100HzInPrimaryK", "SourceChannelValidated"}
# Source-specific and failure-dependent evidence can be absent after table
# concatenation. Missing evidence stays unknown, unless a stage requires it.
OPTIONAL_FLAGS = {"PrimaryKUsable", "PrimaryUsableAutomated", "Use100HzInPrimaryK",
                  "SmoothingStabilityPassed", "CalibrationValid", "CalibrationValidated", "SourceChannelValidated"}


def strict_bool(value, *, field="Boolean", key="", optional=False):
    """Only booleans, numeric 0/1, and trimmed true/false/0/1 strings.

    Optional absent evidence stays pd.NA; malformed tokens always raise.
    """
    if pd.isna(value) or (isinstance(value, str) and not value.strip()):
        if optional:
            return pd.NA
        raise ValueError(f"{field} missing for {key}")
    if isinstance(value, str):
        token = value.strip().lower()
        if token in {"true", "1"}: return True
        if token in {"false", "0"}: return False
    elif (is_bool(value) or isinstance(value, Real)) and value in (0, 1):
        return bool(value)
    raise ValueError(f"{field} invalid Boolean {value!r} for {key}")


def parse_flags(frame, required=()):
    d = frame.copy()
    required = set(required)
    missing = required - set(d.columns)
    if missing:
        raise ValueError(f"Missing required Boolean columns: {sorted(missing)}")
    for name in sorted(FLAGS & set(d.columns)):
        optional = name in OPTIONAL_FLAGS and name not in required
        values = [strict_bool(row[name], field=name, key=row.get("AnimalID", i),
                              optional=optional) for i, row in d.iterrows()]
        d[name] = pd.Series(values, index=d.index, dtype="boolean" if optional else bool)
    usable = pd.Series(False, index=d.index)
    for name in ("StrictEvokedSelected", "ExtensionUsable", "PrimaryKUsable", "TraceUsable"):
        if name in d: usable |= d[name].eq(True).fillna(False)
    if "ExtractionStatus" in d and (usable & d.ExtractionStatus.ne("SUCCESS")).any():
        raise ValueError("Usable row contradicts ExtractionStatus")
    if {"StrictEvokedSelected", "ExtensionUsable"} <= set(d) and (d.ExtensionUsable & ~d.StrictEvokedSelected).any():
        raise ValueError("ExtensionUsable contradicts StrictEvokedSelected")
    # Validate explicitly supplied evidence only. Creating a calibration-validity
    # assessment for legacy rows remains the later calibration/QC task.
    if "Domain" in d:
        historical=d.Domain.eq('HistoricalAppliedK')
        if historical.any():
            if 'Units' not in d or not d.loc[historical,'Units'].eq('hKU').all():
                raise ValueError('HistoricalAppliedK requires explicit nonphysical hKU units')
            for field in ['PhysicalCalibrationValidated','CalibrationValid']:
                if field not in d:raise ValueError('HistoricalAppliedK requires '+field)
                if any(strict_bool(v,field=field) for v in d.loc[historical,field]):
                    raise ValueError('HistoricalAppliedK cannot certify physical calibration')
            for field in ['CalibrationValidated','PhysicalAdmission']:
                if field in d and any(strict_bool(v,field=field,optional=True) is True for v in d.loc[historical,field]):
                    raise ValueError('HistoricalAppliedK cannot assert '+field)
        for name in ("CalibrationValid", "CalibrationValidated"):
            if name in d and (usable & d.Domain.isin(["ExactHistoricalK", "HistoricalCalibratedK_DAT"]) & d[name].eq(False).fillna(False)).any():
                raise ValueError(f"Concentration eligibility contradicts {name}")
    return d


def identities(frame):
    d = frame.copy()
    missing = set(KEYS) - set(d.columns)
    if missing: raise ValueError(f"Missing identity columns: {sorted(missing)}")
    for name in ("Condition", "DateCode", "AnimalID"):
        if d[name].isna().any(): raise ValueError(f"Missing {name}")
        d[name] = d[name].astype(str).str.strip()
    d["DateCode"] = d.DateCode.str.replace(r"\.0$", "", regex=True)
    zt = pd.to_numeric(d.ZT, errors="raise")
    if zt.isna().any() or not zt.isin([3, 8, 15]).all(): raise ValueError("Invalid ZT")
    d["ZT"] = zt.astype(int)
    expected = d.Condition + "_ZT" + d.ZT.astype(str) + "_" + d.DateCode
    bad = ~d.Condition.isin(["Control", "Epileptic"]) | ~d.DateCode.str.fullmatch(r"\d{6}") | d.AnimalID.ne(expected)
    if bad.any(): raise ValueError(f"Identity mismatch: {d.loc[bad, KEYS].to_dict('records')}")
    return d


def authority():
    d = parse_flags(identities(pd.read_csv(AUTHORITY, dtype={"DateCode": str})), ["FinalPrimaryInclude"])
    if d.duplicated(KEYS).any() or len(d) != 47:
        raise ValueError("October authority must contain 47 unique candidate identities")
    included = d[d.FinalPrimaryInclude]
    if included.groupby(["Condition", "ZT"]).size().to_dict() != EXPECTED_COUNTS or set(d.loc[~d.FinalPrimaryInclude, "AnimalID"]) != EXCLUDED:
        raise ValueError("October authority does not match the approved 45/2 decision")
    return d


def validate_manifest(frame):
    d = parse_flags(identities(frame), ["Include"])
    a = authority()
    actual = set(map(tuple, d[KEYS].to_numpy()))
    expected_keys = set(map(tuple, a[KEYS].to_numpy()))
    if d.duplicated(KEYS).any() or actual != expected_keys:
        raise ValueError("Manifest must contain exactly the 47 authoritative unique candidate identities; "
                         f"missing={sorted(expected_keys - actual)}; unknown={sorted(actual - expected_keys)}; "
                         f"duplicates={d.loc[d.duplicated(KEYS, keep=False), KEYS].to_dict('records')}")
    expected = a.set_index("AnimalID").FinalPrimaryInclude
    bad = d.Include.ne(d.AnimalID.map(expected))
    if bad.any(): raise ValueError(f"Include conflicts with October authority: {d.loc[bad, KEYS].to_dict('records')}")
    return d


def validate_animal(row):
    """Guard direct single-animal extraction before source discovery or reading."""
    d = parse_flags(identities(pd.DataFrame([row])), ["Include"])
    a = authority()
    animal = d.iloc[0].AnimalID
    if not d.iloc[0].Include or animal not in set(a.loc[a.FinalPrimaryInclude, "AnimalID"]):
        raise ValueError(f"Excluded or unknown extraction identity: {animal}")
    return d.iloc[0].to_dict()


def admit_rows(frame, *, kind="trace", manifest=None, source=None):
    """Reject a contaminated input table, rather than silently drop its rows.

    Source branches are validated independently before reconciliation. SourceType
    may be included in uniqueness keys for competing candidates, not aggregates.
    """
    if frame.empty:
        if kind == "coverage": raise ValueError("Empty coverage is not completeness evidence")
        return frame.copy()
    d = identities(frame)
    a = authority() if manifest is None else validate_manifest(manifest)
    flag = "FinalPrimaryInclude" if manifest is None else "Include"
    allowed = set(a.loc[a[flag], "AnimalID"])
    bad = ~d.AnimalID.isin(allowed)
    if bad.any(): raise ValueError(f"Excluded or unknown primary identities: {d.loc[bad, KEYS].to_dict('records')}")
    required = {"trace": ["StrictEvokedSelected", "ExtensionUsable"], "protocol": ["ExtensionUsable"],
                "coverage": ["Primary10Hz30Available", "RobustnessEligible"]}[kind]
    d = parse_flags(d, required)
    keys = KEYS + ["Domain", "Region"]
    if kind != "coverage": keys += ["ProtocolID"]
    if kind == "trace": keys += ["Repeat"]
    if source: keys += [source]
    missing = set(keys) - set(d.columns)
    if missing: raise ValueError(f"Missing {kind} key columns: {sorted(missing)}")
    if d[keys].isna().any().any(): raise ValueError(f"Missing {kind} key values")
    if not d.Domain.isin(DOMAINS).all() or not d.Region.isin(["DH", "VH"]).all():
        raise ValueError("Invalid domain/region identity")
    if kind == "trace":
        rep = pd.to_numeric(d.Repeat, errors="raise")
        if not ((rep > 0) & (rep % 1 == 0)).all(): raise ValueError("Invalid technical Repeat")
        d["Repeat"] = rep.astype(int)
    if d.duplicated(keys).any(): raise ValueError(f"Duplicate {kind} identity: {d.loc[d.duplicated(keys, keep=False), keys].to_dict('records')}")
    return d
