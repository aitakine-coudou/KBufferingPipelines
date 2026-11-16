"""Versioned filename crosswalk and admission checks for analysis inputs.

Files keep their producer names. No conversion of domains, units, metrics or
calibration evidence occurs at this boundary.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from .ingress import admit_rows

CONTRACT = "pipeline2-branches-v1"
BRANCH_NAMES = {
    "VoltagePXP": ("VoltagePXP", "RawVoltage_Reconciled"),
    "ExactHistoricalK": ("ExactHistoricalK", "HistoricalCalibratedK_Reconciled"),
}
COMMON = {"Condition", "ZT", "DateCode", "AnimalID", "Region", "ProtocolID", "Domain", "Units",
          "ProtocolFamily", "ExtensionUsable", "EF_AccumulationOverClearance"}
PROTOCOL_METRICS = {"FrequencyHz", "PeakAmplitude", "Peak_RelativeTo2p5Hz", "RiseTime_25_75_s",
                    "DecayTime_75_25_s", "T1e_Direct_s", "PositiveExposure",
                    "K_AUC_Fixed_Positive_per_Peak_s", "UndershootPerPeak"}
KEYS = ["Condition", "ZT", "DateCode", "AnimalID", "Region", "ProtocolID", "Domain"]


@dataclass(frozen=True)
class Branch:
    domain: str
    trace: Path
    protocol: Path
    layout: str


def read_table(path, domain, kind, layout=None):
    """Reject invalid structure; retain legitimate per-metric NA values."""
    d = pd.read_csv(path, dtype={"DateCode": str})
    required = COMMON | ({"Repeat", "StrictEvokedSelected", "ExtractionStatus"} if kind == "trace"
                         else PROTOCOL_METRICS | {"TechnicalRepeatCount"})
    if layout == "clarified":
        required.add("SourceType" if kind == "trace" else "SelectedSourceTypes")
    missing = required - set(d)
    if missing: raise ValueError(f"{CONTRACT}: missing columns in {path}: {sorted(missing)}")
    if d.empty: raise ValueError(f"{CONTRACT}: empty {domain} {kind} branch")
    if "InputContractVersion" in d and not d.InputContractVersion.eq(CONTRACT).all():
        raise ValueError(f"{CONTRACT}: incompatible input contract version in {path}")
    if not d.Domain.eq(domain).all(): raise ValueError(f"{CONTRACT}: wrong/mixed Domain in {path}")
    expected_units = "V" if domain == "VoltagePXP" else "mM"
    if not d.Units.eq(expected_units).all(): raise ValueError(f"{CONTRACT}: wrong Units in {path}")
    d = admit_rows(d, kind=kind)
    usable = d.ExtensionUsable.eq(True).fillna(False)
    if kind == "trace": usable |= d.StrictEvokedSelected.eq(True).fillna(False)
    source_field = "SourceType" if kind == "trace" else "SelectedSourceTypes"
    source = d.get(source_field, pd.Series("", index=d.index)).fillna("").astype(str)
    contains_dat = source.str.split(";").map(lambda parts: any(x.startswith("DAT_") for x in parts))
    channel_valid = d.get("SourceChannelValidated", pd.Series(pd.NA, index=d.index, dtype="boolean")).eq(True).fillna(False)
    if (usable & contains_dat & ~channel_valid).any():
        raise ValueError(f"{CONTRACT}: usable DAT source lacks validated channel evidence in {path}")
    if domain == "ExactHistoricalK":
        valid = d.get("CalibrationValid", pd.Series(pd.NA, index=d.index, dtype="boolean")).eq(True).fillna(False)
        status = d.get("CalibrationValidationStatus", pd.Series("UNKNOWN", index=d.index)).eq("VALIDATED")
        if (usable & ~(valid & status)).any():
            raise ValueError(f"{CONTRACT}: usable concentration branch lacks validated calibration evidence in {path}")
    for name in ({"EF_AccumulationOverClearance"} | (PROTOCOL_METRICS if kind == "protocol" else set())):
        numeric = pd.to_numeric(d[name], errors="coerce")
        if (d[name].notna() & numeric.isna()).any() or np.isinf(numeric).any():
            raise ValueError(f"{CONTRACT}: invalid numeric column {name} in {path}")
    ef = pd.to_numeric(d.EF_AccumulationOverClearance, errors="coerce")
    if (usable & (~np.isfinite(ef) | ef.le(0))).any():
        raise ValueError(f"{CONTRACT}: usable row lacks finite positive EF in {path}")
    if kind == "protocol":
        counts = pd.to_numeric(d.TechnicalRepeatCount, errors="coerce")
        if not (np.isfinite(counts) & counts.ge(1) & counts.eq(counts.round())).all():
            raise ValueError(f"{CONTRACT}: invalid TechnicalRepeatCount in {path}")
    return d


def discover_branches(directory, domains=None):
    """Default two-domain contract; explicit domain selection is a separate scope."""
    directory = Path(directory)
    domains = tuple(BRANCH_NAMES) if domains is None else tuple(domains)
    if not domains or len(set(domains)) != len(domains) or set(domains) - set(BRANCH_NAMES):
        raise ValueError(f"{CONTRACT}: invalid declared branches {domains}")
    branches = []
    for domain in domains:
        options = []
        for prefix in BRANCH_NAMES[domain]:
            files = [directory / f"{prefix}_{kind}_features.csv" for kind in ("trace", "protocol")]
            if any(p.exists() for p in files): options.append(files)
        if len(options) != 1:
            raise ValueError(f"{CONTRACT}: missing or ambiguous {domain} branch filenames")
        tr, pr = options[0]
        if not tr.is_file() or not pr.is_file():
            raise ValueError(f"{CONTRACT}: incomplete {domain} branch; both trace/protocol files required")
        if tr.resolve() == pr.resolve(): raise ValueError(f"{CONTRACT}: aliased branch files")
        layout = "legacy" if tr.name.startswith(domain + "_") else "clarified"
        traces = read_table(tr, domain, "trace", layout)
        protocols = read_table(pr, domain, "protocol", layout)
        selected = traces[traces.ExtensionUsable.eq(True) & traces.StrictEvokedSelected.eq(True)]
        counts = selected.groupby(KEYS, dropna=False).size().rename("ExpectedTechnicalRepeatCount").reset_index()
        comparison = protocols[KEYS + ["TechnicalRepeatCount"]].merge(counts, on=KEYS, how="outer", indicator=True)
        if not comparison._merge.eq("both").all() or not comparison.TechnicalRepeatCount.eq(comparison.ExpectedTechnicalRepeatCount).all():
            raise ValueError(f"{CONTRACT}: protocol/usable-trace key or repeat-count disagreement in {domain}")
        branches.append(Branch(domain, tr, pr, layout))
    paths = [p.resolve() for branch in branches for p in (branch.trace, branch.protocol)]
    if len(set(paths)) != len(paths): raise ValueError(f"{CONTRACT}: branch files must be distinct")
    return branches
