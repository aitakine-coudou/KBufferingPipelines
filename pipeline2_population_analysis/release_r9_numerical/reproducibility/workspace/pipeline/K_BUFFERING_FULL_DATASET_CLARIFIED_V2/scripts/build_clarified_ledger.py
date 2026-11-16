#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

# Shared admission contract in the complementary base engine.
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src"))
from kbuffer_full.ingress import authority, identities, validate_manifest
import pandas as pd
import numpy as np
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter
from openpyxl.worksheet.table import Table, TableStyleInfo

VERSION = "2026-09-02-clarified-ledger-v2"

LEDGER_DATES = {
    ("Control", 3): ["230925","230926","231002","231003","231010","240430","240502"],
    ("Control", 8): ["240205","240206","240213","240214","240220","240228","240312","250204"],
    ("Control", 15): ["240222","240226","240227","240325","240326","240411"],
    ("Epileptic", 3): ["240319","240321","240403","240418","240516","250127"],
    ("Epileptic", 8): ["240404","240514","240515","250128","250219","250327","250415","250505","250506"],
    ("Epileptic", 15): ["250121","250122","250211","250226","250402","250403","250422","250424","250429","250430"],
}

PXP_OVERRIDES = {
    ("Control",8,"240213"): "Redo_Experiment_13.pxp",
    ("Control",8,"240214"): "Redo_Experiment_14.pxp",
    ("Epileptic",8,"240515"): "240515_Pilo_Experiment.pxp",
    ("Epileptic",8,"250415"): "250415_ZT8_Pilo_Experiment.pxp",
}

ADDITIONS = [
    dict(Include=True, Condition="Control", ZT=3, DateCode="240430", AnimalID="Control_ZT3_240430",
         RelativeFolder="Control Experiment/ZT3/240430", PXPOverride="", SelectedPXP="240430_Sham_Experiment.pxp",
         PXPSelectionStatus="UNIQUE", PXPCandidateCount=1, PXPCandidates="240430_Sham_Experiment.pxp",
         DATCount=2, ABFCount=4, RLTCount=0, NotebookCount=1, NotebookFiles="Notebook_30-Apr-2024.docx",
         NotebookQCFlagCount=1, NotebookQCFlags="SPONTANEOUS_ACTIVITY", FilenameRegions="DH;VH",
         DefaultStimOnset_s=30.0, Notes="Added after original scan; present in Kabeer ZT3 control ledger; sham/control; use pre-barium protocols only."),
    dict(Include=True, Condition="Control", ZT=3, DateCode="240502", AnimalID="Control_ZT3_240502",
         RelativeFolder="Control Experiment/ZT3/240502", PXPOverride="", SelectedPXP="240502_Sham_Experiment.pxp",
         PXPSelectionStatus="UNIQUE", PXPCandidateCount=1, PXPCandidates="240502_Sham_Experiment.pxp",
         DATCount=2, ABFCount=6, RLTCount=0, NotebookCount=1, NotebookFiles="Notebook_02-May-2024.docx",
         NotebookQCFlagCount=1, NotebookQCFlags="SPONTANEOUS_ACTIVITY", FilenameRegions="DH;VH",
         DefaultStimOnset_s=30.0, Notes="Added after original scan; present in Kabeer ZT3 control ledger; sham/control; use pre-barium protocols only."),
]

DATE_CORRECTIONS = {
    ("Control",15,"240411"): "Kabeer workbook repeats 240326 in one sheet; Drive and another workbook sheet identify this animal as 240411.",
    ("Epileptic",15,"250122"): "Kabeer workbook repeats 250121 in one sheet; Drive and another workbook sheet identify the second animal as 250122.",
    ("Epileptic",15,"250402"): "PXP filename says 250401; folder, notebook, ABF and Kabeer clarification identify the animal as 02-Apr-2025 / 250402.",
}

SPECIAL_NOTES = {
    ("Control",3,"230925"): "Use same calibration as 230926. Sensor-oscillation note is treated as removable noise: smooth and test landmark stability; do not exclude animal automatically.",
    ("Control",3,"250401"): "Not present in Kabeer's final ZT3 control Excel ledger; excluded from primary cohort after 240430 and 240502 were added.",
    ("Control",8,"240214"): "Kabeer confirmed Redo_Experiment_14.pxp. First DH 100-Hz recording was interrupted/repeated; 100 Hz is excluded from primary K robustness.",
    ("Epileptic",3,"240516"): "VH only; DH was not acquired. Include in VH marginal analyses; omit from paired DH-VH contrasts.",
    ("Epileptic",8,"240515"): "K4 before sensor interruption; K1 after interruption. DH 10-Hz/30-s repeat 2 interrupted and excluded; later DH 5-Hz/20-s and 2.5-Hz/40-s are admissible with K1. All VH analytical protocols use K1.",
    ("Epileptic",8,"250128"): "DH only; VH was not acquired. Include in DH marginal analyses; omit from paired DH-VH contrasts.",
    ("Epileptic",8,"250415"): "Included in Kabeer Excel. No notebook; include using DAT/ABF/PXP provenance and waveform QC. Main PXP is 250415_ZT8_Pilo_Experiment.pxp.",
    ("Epileptic",8,"250505"): "Notebook oscillation label denotes K-channel noise. Apply Igor-equivalent binomial-100 smoothing sensitivity; keep if kinetic landmarks are stable.",
    ("Epileptic",8,"250506"): "Notebook oscillation label denotes K-channel noise; no 50-Hz filter on K channel. Apply binomial-100 smoothing sensitivity. VH K electrode was in stratum oriens near CA2, not usual CA1 stratum radiatum; retain with layer sensitivity flag.",
    ("Epileptic",15,"250424"): "Stored PXP calibrated waves are incomplete for VH 5-Hz/20-s and 2.5-Hz/40-s. Recover raw DAT/PXP waves and apply calibration inferred from same-date paired raw/calibrated waves or PXP/RLT/ABF provenance.",
}


def build(base_manifest: pd.DataFrame) -> pd.DataFrame:
    d = base_manifest.copy()
    d["DateCode"] = d["DateCode"].astype(str).str.replace(r"\.0$", "", regex=True)
    for row in ADDITIONS:
        key = (row["Condition"], row["ZT"], row["DateCode"])
        exists = ((d.Condition == key[0]) & (pd.to_numeric(d.ZT, errors="coerce") == key[1]) & (d.DateCode == key[2])).any()
        if not exists:
            d = pd.concat([d, pd.DataFrame([row])], ignore_index=True, sort=False)

    ledger_sets = {k:set(v) for k,v in LEDGER_DATES.items()}
    d["KabeerLedgerIncluded"] = [str(r.DateCode) in ledger_sets.get((r.Condition,int(r.ZT)), set()) for r in d.itertuples()]
    d = identities(d)
    d["Include"] = d.AnimalID.map(authority().set_index("AnimalID").FinalPrimaryInclude)
    d = validate_manifest(d)
    d["FinalCohortDecision"] = np.where(d.Include, "INCLUDE_PRIMARY", "EXCLUDE_PRIMARY")
    d["ExclusionReason"] = ""
    mask250 = (d.Condition=="Control") & (pd.to_numeric(d.ZT)==3) & (d.DateCode=="250401")
    d.loc[mask250,"ExclusionReason"] = "Not in Kabeer's final Control-ZT3 Excel ledger; replaced/superseded in the primary cohort by later-added 240430 and 240502 data. Retain only as excluded audit/sensitivity material."

    d.loc[d.AnimalID.eq("Epileptic_ZT8_240515"), "ExclusionReason"] = "Excluded entirely from the primary cohort by the October 13 authority; historical rescue rules do not override this decision."

    if "PXPOverride" not in d.columns:
        d["PXPOverride"] = ""
    d["PXPOverride"] = d["PXPOverride"].astype("string").fillna("")
    for key, name in PXP_OVERRIDES.items():
        m = (d.Condition==key[0]) & (pd.to_numeric(d.ZT)==key[1]) & (d.DateCode==key[2])
        d.loc[m,"PXPOverride"] = name

    d["FinalPXP"] = np.where(d.PXPOverride.astype(str).str.strip().ne(""), d.PXPOverride, d.SelectedPXP)
    d["PXPDecisionStatus"] = np.where(d.PXPOverride.astype(str).str.strip().ne(""), "RESOLVED_BY_ACQUIRER", d.PXPSelectionStatus)
    d["KabeerLedgerCorrection"] = ""
    for key, note in DATE_CORRECTIONS.items():
        m=(d.Condition==key[0])&(pd.to_numeric(d.ZT)==key[1])&(d.DateCode==key[2])
        d.loc[m,"KabeerLedgerCorrection"] = note

    # Global scientific rules.
    d["RawPhysiologyPriority"] = "DAT>ABF>PXP_RAW"
    d["CalibratedKPolicy"] = "Apply validated historical calibration to selected raw physiology; use stored PXP K wave as calibration/history validation, not sole raw-data authority"
    d["SingleUsableTrialAllowed"] = True
    d["MinimumUsableTrialsPerProtocol"] = 1
    d["PrimaryKProtocols"] = "2.5Hz_40s;5Hz_20s;10Hz_10s;10Hz_30s"
    d["PrimaryRobustnessMinProtocols"] = 3
    d["Use100HzInPrimaryK"] = False
    d["Use100HzPurpose"] = "LFP conditioning and separate sensitivity only"
    d["PreBariumOnly"] = True
    d["BaselineZeroingPolicy"] = "Robust pre-stimulus median; robust linear detrend when baseline drift exceeds noise; compare with PXP zeroing history"
    d["SmoothingPolicy"] = "Primary Hampel+median+1.5-Hz low-pass; Igor binomial-100 sensitivity when noise/oscillation is flagged"
    d["OscillationPolicy"] = "Noise annotation, not automatic exclusion; require stable peak/25-75 landmarks after smoothing"
    d["ExpectedRegions"] = d["FilenameRegions"].fillna("")
    d["KnownMissingRegions"] = ""
    d.loc[(d.Condition=="Epileptic")&(pd.to_numeric(d.ZT)==3)&(d.DateCode=="240516"),"KnownMissingRegions"]="DH"
    d.loc[(d.Condition=="Epileptic")&(pd.to_numeric(d.ZT)==8)&(d.DateCode=="250128"),"KnownMissingRegions"]="VH"
    d["RecordingLayer"] = "CA1 stratum radiatum unless noted"
    d.loc[(d.Condition=="Epileptic")&(pd.to_numeric(d.ZT)==8)&(d.DateCode=="250506"),"RecordingLayer"]="DH: CA1 SR; VH: stratum oriens near CA2"
    d["SensitivityFlags"] = ""
    d.loc[d.DateCode.isin(["230925","250505","250506"]),"SensitivityFlags"] = "SMOOTHING_METHOD"
    d.loc[(d.Condition=="Epileptic")&(pd.to_numeric(d.ZT)==8)&(d.DateCode=="250506"),"SensitivityFlags"] = "SMOOTHING_METHOD;VH_RECORDING_LAYER"
    d.loc[(d.Condition=="Epileptic")&(pd.to_numeric(d.ZT)==8)&(d.DateCode=="250415"),"SensitivityFlags"] = "NO_NOTEBOOK_LEAVE_ONE_OUT"
    d.loc[(d.Condition=="Epileptic")&(pd.to_numeric(d.ZT)==15)&(d.DateCode=="250424"),"SensitivityFlags"] = "CALIBRATION_SOURCE_COMPLETION"
    d["SpecialClarification"] = ""
    for key,note in SPECIAL_NOTES.items():
        m=(d.Condition==key[0])&(pd.to_numeric(d.ZT)==key[1])&(d.DateCode==key[2])
        d.loc[m,"SpecialClarification"] = note

    d["BlockingHumanAmbiguity"] = False
    d["AutomatedGateRequired"] = "STANDARD_SOURCE_AND_QC_GATE"
    d.loc[(d.Condition=="Epileptic")&(pd.to_numeric(d.ZT)==8)&(d.DateCode=="240515"),"AutomatedGateRequired"]="CALIBRATION_SWITCH_AND_DAT_FALLBACK_GATE"
    d.loc[(d.Condition=="Epileptic")&(pd.to_numeric(d.ZT)==15)&(d.DateCode=="250424"),"AutomatedGateRequired"]="MISSING_STORED_K_DAT_CALIBRATION_GATE"
    d.loc[d.DateCode.isin(["230925","250505","250506"]),"AutomatedGateRequired"]="SMOOTHING_STABILITY_GATE"
    d.loc[~d.Include,"AutomatedGateRequired"]="EXCLUDED_FROM_PRIMARY"

    d["Version"] = VERSION
    # Stable sort.
    d["ZT"] = pd.to_numeric(d["ZT"], errors="raise").astype(int)
    d = d.sort_values(["Condition","ZT","DateCode"], key=lambda s: s.map({"Control":0,"Epileptic":1}) if s.name=="Condition" else s).reset_index(drop=True)
    return d


def protocol_rules() -> pd.DataFrame:
    return pd.DataFrame([
        {"Rule":"PRIMARY_K_PROTOCOL_SET","Value":"2.5Hz_40s;5Hz_20s;10Hz_10s;10Hz_30s","Rationale":"Core K-load/challenge set; all low-frequency labels normalized to 2.5 Hz/40 s."},
        {"Rule":"PRIMARY_ROBUSTNESS_MIN_PROTOCOLS","Value":"3","Rationale":"Three distinct valid loads are sufficient for an animal-region slope; report N points, protocols used, R2, and leave-one-protocol-out range."},
        {"Rule":"MIN_VALID_TRIALS_PER_PROTOCOL","Value":"1","Rationale":"One clean trial provides the animal-protocol estimate; two trials quantify technical repeatability and are not extra biological replicates."},
        {"Rule":"100HZ_K_POLICY","Value":"EXCLUDE_PRIMARY_K","Rationale":"100 Hz/1 s is principally a conditioning/LFP protocol; retain for LFP and separate K sensitivity only."},
        {"Rule":"BARIUM_POLICY","Value":"PRE_BARIUM_ONLY_PRIMARY","Rationale":"Use standard pre-barium protocol trials for the state/region disease analysis; post-barium responses are a separate perturbation dataset."},
        {"Rule":"SPONTANEOUS_ACTIVITY_POLICY","Value":"TRIAL_LEVEL_OVERLAP_QC","Rationale":"Do not exclude an animal for spontaneous activity alone; exclude/flag a trial only when activity overlaps baseline, rise, peak, or recovery landmarks."},
        {"Rule":"MISSING_REGION_POLICY","Value":"NO_IMPUTATION","Rationale":"Single-region animals contribute to marginal regional summaries but not paired DH-VH contrasts."},
    ])


def source_rules() -> pd.DataFrame:
    return pd.DataFrame([
        {"Stage":"Raw physiology","Priority":1,"Source":"DAT","Use":"Primary source when protocol series is identifiable and trace passes QC","Failover":"ABF"},
        {"Stage":"Raw physiology","Priority":2,"Source":"ABF","Use":"Continuous/raw cross-check and fallback when DAT is missing/unreadable; event must be identified by tag/LFP","Failover":"PXP_RAW"},
        {"Stage":"Raw physiology","Priority":3,"Source":"PXP_RAW","Use":"Fallback when original acquisition trace is unavailable; audit against DAT/ABF when both exist","Failover":"MISSING"},
        {"Stage":"Calibration","Priority":1,"Source":"PXP_HISTORY_OR_STORED_K","Use":"Recover actual historical equation/zeroing; stored K wave validates the transform","Failover":"RLT"},
        {"Stage":"Calibration","Priority":2,"Source":"RLT","Use":"Recover model family and coefficients where exact result parameters are stored","Failover":"CALIBRATION_ABF"},
        {"Stage":"Calibration","Priority":3,"Source":"CALIBRATION_ABF","Use":"Reconstruct calibration from tagged stable plateaus using the documented model; label reconstructed","Failover":"RAW_VOLTAGE_ONLY"},
        {"Stage":"No calibration","Priority":4,"Source":"RAW_VOLTAGE_ONLY","Use":"Retain calibration-independent timing/EF; omit absolute mM and mM/s claims","Failover":"NONE"},
    ])


def calibration_segments() -> pd.DataFrame:
    rows = [
        {"Condition":"Control","ZT":3,"DateCode":"230925","Region":"*","ProtocolID":"*","Repeat":"*","SeriesRange":"*","CalibrationID":"SAME_AS_230926","Action":"USE","Source":"230926 calibration/PXP equation","Notes":"Confirmed by Kabeer."},
        {"Condition":"Epileptic","ZT":8,"DateCode":"240515","Region":"DH","ProtocolID":"100Hz_1s","Repeat":"1;2","SeriesRange":"004;010","CalibrationID":"K4_290424","Action":"K_SENSITIVITY_ONLY","Source":"24515001.abf + PXP history","Notes":"100 Hz excluded from primary K."},
        {"Condition":"Epileptic","ZT":8,"DateCode":"240515","Region":"DH","ProtocolID":"10Hz_10s","Repeat":"1;2","SeriesRange":"006;012","CalibrationID":"K4_290424","Action":"USE","Source":"24515001.abf + PXP history","Notes":"Before interruption."},
        {"Condition":"Epileptic","ZT":8,"DateCode":"240515","Region":"DH","ProtocolID":"10Hz_30s","Repeat":"1","SeriesRange":"008","CalibrationID":"K4_290424","Action":"USE","Source":"24515001.abf + PXP history","Notes":"Before interruption."},
        {"Condition":"Epileptic","ZT":8,"DateCode":"240515","Region":"DH","ProtocolID":"10Hz_30s","Repeat":"2","SeriesRange":"014","CalibrationID":"NONE","Action":"EXCLUDE_TRIAL","Source":"Notebook/acquirer clarification","Notes":"Interrupted due to sensor malformation; one usable trial is sufficient."},
        {"Condition":"Epileptic","ZT":8,"DateCode":"240515","Region":"DH","ProtocolID":"5Hz_20s","Repeat":"1;2","SeriesRange":"016;020","CalibrationID":"K1_POST_SWITCH","Action":"USE_DAT_FALLBACK","Source":"Infer K1 from paired post-switch PXP raw/stored K or PXP history","Notes":"Valid after sensor replacement."},
        {"Condition":"Epileptic","ZT":8,"DateCode":"240515","Region":"DH","ProtocolID":"2.5Hz_40s","Repeat":"1;2","SeriesRange":"018;022","CalibrationID":"K1_POST_SWITCH","Action":"USE_DAT_FALLBACK","Source":"Infer K1 from paired post-switch PXP raw/stored K or PXP history","Notes":"Valid after sensor replacement."},
        {"Condition":"Epileptic","ZT":8,"DateCode":"240515","Region":"VH","ProtocolID":"*","Repeat":"*","SeriesRange":"*","CalibrationID":"K1_POST_SWITCH","Action":"USE","Source":"Post-switch main PXP paired raw/stored K + history","Notes":"All analytical VH protocols after replacement; ignore 100 Hz in primary K."},
        {"Condition":"Epileptic","ZT":15,"DateCode":"250424","Region":"VH","ProtocolID":"5Hz_20s;2.5Hz_40s","Repeat":"1;2","SeriesRange":"016;018;020;022","CalibrationID":"SAME_DATE_VH_SENSOR","Action":"USE_DAT_OR_PXP_RAW_FALLBACK","Source":"Infer from same-date paired VH raw/stored K; then PXP history/RLT/calibration ABF","Notes":"Stored calibrated PXP waves absent; raw voltage exists."},
    ]
    return pd.DataFrame(rows)


def qc_rules() -> pd.DataFrame:
    return pd.DataFrame([
        {"Scope":"GLOBAL","Condition":"*","ZT":"*","DateCode":"*","Region":"*","ProtocolID":"*","Repeat":"*","Action":"ALLOW_ONE_VALID_TRIAL","Reason":"Technical repeats estimate measurement variability; one valid trial is sufficient for the animal-protocol value."},
        {"Scope":"GLOBAL","Condition":"*","ZT":"*","DateCode":"*","Region":"*","ProtocolID":"100Hz_1s","Repeat":"*","Action":"EXCLUDE_PRIMARY_K_KEEP_LFP_SENSITIVITY","Reason":"Conditioning/LFP protocol, not part of primary K robustness."},
        {"Scope":"GLOBAL","Condition":"*","ZT":"*","DateCode":"*","Region":"*","ProtocolID":"*","Repeat":"*","Action":"PRE_BARIUM_ONLY","Reason":"Primary homeostatic comparison uses pre-barium trials."},
        {"Scope":"GLOBAL","Condition":"*","ZT":"*","DateCode":"*","Region":"*","ProtocolID":"*","Repeat":"*","Action":"ROBUST_ZERO_AND_DRIFT_CORRECT","Reason":"PXP zeroing is provenance; raw DAT/ABF use robust pre-stimulus median and linear drift correction when needed."},
        {"Scope":"NOISE","Condition":"Control","ZT":3,"DateCode":"230925","Region":"VH","ProtocolID":"*","Repeat":"*","Action":"SMOOTH_AND_VALIDATE_NOT_AUTOEXCLUDE","Reason":"Oscillation is acquisition noise; apply standard denoising and Igor binomial-100 sensitivity. Exclude only if kinetic landmarks remain unstable."},
        {"Scope":"NOISE","Condition":"Epileptic","ZT":8,"DateCode":"250505","Region":"DH;VH","ProtocolID":"*","Repeat":"*","Action":"SMOOTH_AND_VALIDATE_NOT_AUTOEXCLUDE","Reason":"Kabeer identified oscillatory component as noise removed by Igor binomial smoothing."},
        {"Scope":"NOISE","Condition":"Epileptic","ZT":8,"DateCode":"250506","Region":"DH;VH","ProtocolID":"*","Repeat":"*","Action":"SMOOTH_AND_VALIDATE_NOT_AUTOEXCLUDE","Reason":"K-channel noise; no 50-Hz filter. Require smoothing-method concordance."},
        {"Scope":"ANATOMY","Condition":"Epileptic","ZT":8,"DateCode":"250506","Region":"VH","ProtocolID":"*","Repeat":"*","Action":"INCLUDE_WITH_LAYER_SENSITIVITY","Reason":"K electrode located in stratum oriens near CA2 rather than usual CA1 stratum radiatum."},
        {"Scope":"TRIAL","Condition":"Epileptic","ZT":8,"DateCode":"240515","Region":"DH","ProtocolID":"10Hz_30s","Repeat":"2","Action":"EXCLUDE_TRIAL","Reason":"Interrupted due to sensor malformation; repeat 1 remains valid."},
        {"Scope":"MISSING_METADATA","Condition":"Epileptic","ZT":8,"DateCode":"250415","Region":"DH;VH","ProtocolID":"*","Repeat":"*","Action":"INCLUDE_WITH_PROVENANCE_AND_LOO","Reason":"Included in Kabeer Excel; no notebook. Use raw/PXP/RLT evidence and leave-one-animal-out sensitivity."},
    ])


def reconciliation() -> pd.DataFrame:
    return pd.DataFrame([
        {"Issue":"Control ZT3 250401","Evidence":"Drive folder exists; absent from Kabeer final Excel","Resolution":"EXCLUDE primary; retain audit only","Blocking":False},
        {"Issue":"Control ZT3 240430/240502","Evidence":"Present in updated Drive and Kabeer Excel","Resolution":"INCLUDE; pre-barium standard protocols only","Blocking":False},
        {"Issue":"Control ZT8 240213","Evidence":"Acquirer clarification","Resolution":"Use Redo_Experiment_13.pxp","Blocking":False},
        {"Issue":"Control ZT8 240214","Evidence":"Acquirer clarification","Resolution":"Use Redo_Experiment_14.pxp; ignore 100-Hz K in primary analysis","Blocking":False},
        {"Issue":"Pilo ZT8 240515","Evidence":"Notebook + acquirer clarification + DAT/ABF/PXP","Resolution":"K4 before interruption, K1 after; exclude DH 10Hz30 repeat2; recover later DH protocols from DAT","Blocking":False},
        {"Issue":"Pilo ZT8 250415","Evidence":"Explicitly present in Kabeer Excel","Resolution":"INCLUDE; use full PXP, not small partial workspace","Blocking":False},
        {"Issue":"Control ZT15 repeated 240326","Evidence":"Drive contains 240326 and 240411","Resolution":"Second Excel label corrected to 240411","Blocking":False},
        {"Issue":"Pilo ZT15 repeated 250121","Evidence":"Drive contains 250121 and 250122","Resolution":"Second Excel label corrected to 250122","Blocking":False},
        {"Issue":"Pilo ZT15 250402 PXP date","Evidence":"Folder/notebook/ABF + acquirer clarification","Resolution":"Treat filename 250401 as the 02-Apr-2025 / 250402 animal","Blocking":False},
        {"Issue":"2.5-Hz protocol labels","Evidence":"Acquirer clarification + notebook protocols","Resolution":"Normalize all to 2.5Hz/40s","Blocking":False},
        {"Issue":"100-Hz K protocol","Evidence":"Acquirer clarification","Resolution":"Exclude from primary K robustness; retain LFP conditioning/sensitivity","Blocking":False},
        {"Issue":"Oscillation labels","Evidence":"Acquirer clarification","Resolution":"Treat as noise; smooth and quantify sensitivity; no blanket exclusion","Blocking":False},
    ])


def write_workbook(path: Path, sheets: dict[str,pd.DataFrame]):
    wb=Workbook(); wb.remove(wb.active)
    header_fill=PatternFill('solid',fgColor='1F4E78'); header_font=Font(color='FFFFFF',bold=True)
    sub_fill=PatternFill('solid',fgColor='D9EAF7'); thin=Side(style='thin',color='D9E1F2')
    for name,df in sheets.items():
        ws=wb.create_sheet(name[:31]); ws.freeze_panes='A2'; ws.auto_filter.ref=f"A1:{get_column_letter(max(1,len(df.columns)))}{max(1,len(df)+1)}"
        for j,c in enumerate(df.columns,1):
            cell=ws.cell(1,j,c);cell.fill=header_fill;cell.font=header_font;cell.alignment=Alignment(horizontal='center',vertical='center',wrap_text=True);cell.border=Border(bottom=thin)
        for i,row in enumerate(df.itertuples(index=False,name=None),2):
            for j,val in enumerate(row,1):
                if pd.isna(val): val=None
                cell=ws.cell(i,j,val); cell.alignment=Alignment(vertical='top',wrap_text=True)
        # Conditional row fills for cohort decisions.
        if name=='Cohort_Final' and 'FinalCohortDecision' in df.columns:
            col=df.columns.get_loc('FinalCohortDecision')+1
            for i in range(2,len(df)+2):
                if ws.cell(i,col).value=='EXCLUDE_PRIMARY':
                    for j in range(1,len(df.columns)+1): ws.cell(i,j).fill=PatternFill('solid',fgColor='FCE4D6')
        for j,c in enumerate(df.columns,1):
            sample=[str(c)]+[str(v) for v in df[c].head(100).dropna()]
            width=min(48,max(10,max(len(x) for x in sample)+2)); ws.column_dimensions[get_column_letter(j)].width=width
        ws.row_dimensions[1].height=36
        if len(df)>0 and len(df.columns)>0:
            ref=f"A1:{get_column_letter(len(df.columns))}{len(df)+1}"
            tab=Table(displayName=f"T_{name.replace(' ','_').replace('-','_')[:20]}",ref=ref)
            tab.tableStyleInfo=TableStyleInfo(name='TableStyleMedium2',showFirstColumn=False,showLastColumn=False,showRowStripes=True,showColumnStripes=False)
            ws.add_table(tab)
    wb.save(path)


def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--base-manifest',type=Path,required=True); ap.add_argument('--output-dir',type=Path,required=True); args=ap.parse_args()
    args.output_dir.mkdir(parents=True,exist_ok=True)
    base=pd.read_csv(args.base_manifest,dtype={'DateCode':str})
    cohort=build(base)
    sheets={
        'Cohort_Final':cohort,
        'Protocol_Rules':protocol_rules(),
        'Source_Priority':source_rules(),
        'Calibration_Segments':calibration_segments(),
        'QC_Rules':qc_rules(),
        'Resolved_Ambiguities':reconciliation(),
    }
    final_audit = args.output_dir / 'Final_Ambiguity_Audit.csv'
    if final_audit.exists():
        sheets['Final_Ambiguity_Audit'] = pd.read_csv(final_audit)
    for name,df in sheets.items(): df.to_csv(args.output_dir/f'{name}.csv',index=False)
    write_workbook(args.output_dir/'K_BUFFERING_FINAL_CLARIFIED_DATA_LEDGER.xlsx',sheets)
    counts=cohort.groupby(['Condition','ZT'])['Include'].sum().reset_index(name='NIncluded')
    summary={"Version":VERSION,"Rows":len(cohort),"Included":int(cohort.Include.sum()),"Excluded":int((~cohort.Include).sum()),"BlockingHumanAmbiguities":int(cohort.BlockingHumanAmbiguity.sum()),"ByCell":counts.to_dict('records')}
    (args.output_dir/'LEDGER_SUMMARY.json').write_text(json.dumps(summary,indent=2))
    print(json.dumps(summary,indent=2))

if __name__=='__main__': main()
