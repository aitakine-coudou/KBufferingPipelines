"""Bounded metadata inventory; no raw trace, calibration or simulation execution."""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import re
import zipfile

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
OUT = Path(__file__).resolve().parents[1]
DATA = OUT / "data"
RUNS = ROOT / "extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs"
R6 = RUNS / "pipeline2_applied_calibration_r6_20261015T191034Z/01_inventory"
R2 = RUNS / "pipeline2_r2_20261014T212325Z"
R9 = RUNS / "pipeline2_full_advanced_r9_20261017T183242Z"
KEY = ["AnimalID", "Region", "ProtocolID", "Repeat"]


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    DATA.mkdir(parents=True, exist_ok=True)
    accepted_path = R9 / "02_population_adjudicated/historical_trial_features.csv"
    dat_path = R2 / "01_dat_raw/dat_trace_features.csv"
    channels_path = R2 / "01_dat_channel_admitted/dat_channel_admission_audit.csv"
    waves_path = R6 / "wave_inventory.csv"
    accepted = pd.read_csv(accepted_path)
    accepted = accepted[accepted.ProtocolID.eq("10Hz_30s")].copy()
    dat = pd.read_csv(dat_path)
    dat = dat[dat.ProtocolID.eq("10Hz_30s")].copy()
    assert not dat.duplicated(KEY).any()
    assert not accepted.duplicated(KEY).any()
    retained = [*KEY, "DATFile", "GroupIndex", "SeriesIndex", "SeriesLabel", "LFPStimVerified",
                "LFPStimReason", "LFPTrainAbsoluteIntegral_Vs", "LFPBaselineMAD_V", "LFPTrainRMS_V"]
    table = accepted[["Condition", "ZT", "DateCode", *KEY]].merge(
        dat[retained], on=KEY, how="left", validate="one_to_one", indicator=True)
    table["LegacyDATMeasurementPresent"] = table._merge.eq("both")
    table["RecordedIntegralFinite"] = np.isfinite(table.LFPTrainAbsoluteIntegral_Vs)
    table["RecordedDATExists"] = table.DATFile.apply(lambda p: isinstance(p, str) and (ROOT / p).is_file())
    table["DirectionalLFPAdmission"] = False
    table["AdmissionReason"] = "UNBLANKED_STIMULUS_SANITY_INTEGRAL_NOT_VALIDATED_NEURONAL_DRIVE_MEASUREMENT"
    table.loc[~table.LegacyDATMeasurementPresent, "AdmissionReason"] = "NO_MATCHED_LEGACY_DAT_MEASUREMENT"
    table.drop(columns="_merge").to_csv(DATA / "lfp_trial_availability.csv", index=False)
    channels = pd.read_csv(channels_path)
    channels = channels[channels.ProtocolID.eq("10Hz_30s")].copy()
    channels = channels.merge(accepted[KEY], on=KEY, how="inner", validate="one_to_one")
    channels[[*KEY, "DATFile", "GroupIndex", "SeriesIndex", "SelectedLFPChannel", "DATChannelHeadersJSON"]].to_csv(
        DATA / "lfp_recorded_channel_headers.csv", index=False)
    waves = pd.read_csv(waves_path)
    candidates = waves[waves.Wave.str.contains("10Hz30", case=False) & waves.Wave.str.contains("lfp", case=False)].copy()
    candidates["Kind"] = np.where(candidates.Wave.str.contains("integral", case=False),
                                   "HISTORICAL_PER_PULSE_INTEGRAL", "HISTORICAL_LFP_WAVE")
    candidates.to_csv(DATA / "lfp_zt3_existing_wave_candidates.csv", index=False)
    history = []
    for path in sorted(R6.glob("*/history.txt")):
        for line, text in enumerate(path.read_text(errors="replace").splitlines(), 1):
            if re.search(r'PopSpike\([^\n]*10Hz30', text, flags=re.I):
                history.append({"AnimalID": path.parent.name, "HistoryFile": str(path.relative_to(ROOT)),
                                "HistoryLine": line, "Statement": text.lstrip("�")})
    pd.DataFrame(history).to_csv(DATA / "lfp_zt3_integral_history_calls.csv", index=False)
    procedures = []
    for path in sorted(R6.glob("*/procedure*.txt")):
        text = path.read_text(errors="replace")
        procedures.append({"AnimalID": path.parent.name, "Path": str(path.relative_to(ROOT)),
                           "SHA256": sha(path), "PopSpikeDefinitionPresent": bool(re.search(r'(?i)function\s+PopSpike', text))})
    pd.DataFrame(procedures).to_csv(DATA / "lfp_procedure_availability.csv", index=False)
    # Numerical experimental outputs and reference bootstrap draws were separately
    # examined by filename; these are not whole-cell simulation trajectories.
    skip = {"Kabeer_data", "runs", "releases", "appendix_b_delivery", ".git", ".venv", ".venv-r2",
            "__pycache__", "site-packages", "node_modules"}
    numerical = []
    procedures_found = []
    for base, dirs, files in os.walk(ROOT):
        dirs[:] = [d for d in dirs if d not in skip]
        for name in files:
            path = Path(base) / name
            if path.suffix.lower() in {".npz", ".npy", ".mat", ".h5", ".hdf5", ".m"}:
                numerical.append(str(path.relative_to(ROOT)))
            if path.suffix.lower() == ".ipf":
                procedures_found.append(str(path.relative_to(ROOT)))
    thesis_zip = ROOT / "context/THESIS_OVERLEAF_UNDER_50MB.zip"
    with zipfile.ZipFile(thesis_zip) as archive:
        thesis_entries = [i.filename for i in archive.infolist() if i.filename.lower().endswith(
            (".npz", ".npy", ".mat", ".h5", ".hdf5", ".csv", ".m", ".py", ".ipf"))]
    inputs = [accepted_path, dat_path, channels_path, waves_path, thesis_zip,
              ROOT / "extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/local_trace.py"]
    summary = {
        "AcceptedTrialSlots": len(table), "MatchedLegacyDATRows": int(table.LegacyDATMeasurementPresent.sum()),
        "FiniteLegacyLFPIntegrals": int(table.RecordedIntegralFinite.sum()),
        "ExistingDATPaths": int(table.RecordedDATExists.sum()),
        "LFPStimVerification": table.LFPStimReason.fillna("NO_MEASUREMENT").value_counts().to_dict(),
        "ZT3LFPRelatedWaveCandidates": len(candidates),
        "ZT3LFPKinds": candidates.Kind.value_counts().to_dict(),
        "ZT3AnimalsWithLFPRelatedCandidates": int(candidates.AnimalID.nunique()),
        "ZT3PopSpike10Hz30Calls": len(history),
        "PreservedProcedureTextsChecked": len(procedures),
        "PopSpikeDefinitionsFound": sum(p["PopSpikeDefinitionPresent"] for p in procedures),
        "AdditionalIPFFilesFound": procedures_found,
        "WholeCellNumericalCandidatesOutsideExperimentalRuns": numerical,
        "ThesisZipNumericalOrCodeEntries": thesis_entries,
        "WholeCellTrajectoriesAvailable": False,
        "LFPPhysicallyAbsent": False,
        "DirectionalLFPInferenceAdmitted": False,
        "Reasons": ["Existing DAT LFP integral is an unblanked absolute-voltage stimulus sanity check.",
                    "Historical PSP and full integral recipes depend on an unavailable PopSpike implementation.",
                    "Per-pulse blanking/integration limits and the choice between PSP and full integral are not established.",
                    "No accepted matched five-second LFP-bin table or cleaned trace export was located."],
        "Inputs": [{"Path": str(p.relative_to(ROOT)), "SHA256": sha(p)} for p in inputs],
    }
    (DATA / "lfp_model_availability.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps({k: v for k, v in summary.items() if k != "Inputs"}, indent=2))


if __name__ == "__main__":
    main()
