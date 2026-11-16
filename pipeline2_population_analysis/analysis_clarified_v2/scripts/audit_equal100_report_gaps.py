#!/usr/bin/env python3
"""Exact eight historical equal100 Robustness omissions from frozen metadata.

Reads saved feature/eligibility/source/reference tables only. It does not change
any admission flag, calculate a new scientific endpoint or process recordings.
"""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
import pandas as pd

PIDS=['2.5Hz_40s','5Hz_20s','10Hz_10s']
ID=['Domain','Condition','ZT','DateCode','AnimalID','Region']
CASES={
('Control_ZT15_240222','VH'):('SOURCE_STATE_UNRESOLVED','REPLAY_MISMATCH_WITH_IDENTITY_VERIFIED',
 '2.5Hz40 recorded output and voltage identity exist; both reconstructed historical states fail the unchanged full-waveform tolerance. This is not an absent recording or wrong animal/repeat identity.'),
('Control_ZT15_240325','DH'):('SOURCE_STATE_UNRESOLVED','UNKNOWN_HISTORICAL_SMOOTHING_STATE',
 'Stored outputs and acquisition identities exist. Smooth60 runtime/branch processing is not identifiable; fixed documented branch does not reproduce the stored output. No new source promotion.'),
('Control_ZT15_240325','VH'):('SOURCE_STATE_UNRESOLVED','UNKNOWN_HISTORICAL_SMOOTHING_STATE',
 'Stored outputs and acquisition identities exist. Smooth60 runtime/branch processing is not identifiable; fixed documented branch does not reproduce the stored output. No new source promotion.'),
('Epileptic_ZT3_250127','DH'):('INSUFFICIENT_VALID_PROTOCOLS','DISJOINT_ELIGIBLE_PEAK_AND_EF_TECHNICAL_TRIALS',
 '10Hz10 repeat1 peak eligible but decay25 missing, so EF ineligible; repeat2 EF eligible but peak excluded by unresolved trial-specific prefactor. Never combine repeat1 peak and repeat2 EF.'),
('Epileptic_ZT8_250327','VH'):('METRIC_QC_FAILED','DECAY25_CROSSING_NOT_OBSERVED',
 'Both5Hz20 repeats have eligible peaks and high SNR, but no decay25 crossing in the accepted isotonic decay window; EF and clearance landmarks fail.'),
('Epileptic_ZT15_250211','VH'):('METRIC_QC_FAILED','SNR_BELOW_5',
 'Both2.5Hz40 repeats fail the fixed SNR5 gate (1.05934 and0.07805); a finite repeat2 EF is not admitted evidence of usable signal.'),
('Epileptic_ZT15_250402','VH'):('METRIC_QC_FAILED','DECAY_LANDMARKS_NOT_OBSERVED',
 'Both2.5Hz40 peaks are eligible. Repeat1 lacks both decay75 and25 crossings; repeat2 lacks decay25. Finite fitted tau does not supply missing crossings.'),
('Epileptic_ZT15_250424','VH'):('SOURCE_STATE_UNRESOLVED','NO_IDENTIFIED_HISTORICAL_LOW_FREQUENCY_K_STATE',
 'Original low-frequency voltage imports/recordings exist, but no matching historical low-frequency calibration assignment/storedK is admitted. This is missing K processing/reference state, not absent acquisition. Qualified candidates remain outside primary admission.'),
}


def reason_rule(reason):
    s=str(reason).upper()
    cats=[];rule=''
    if s in {'','NAN','ESTIMATED','ELIGIBLE','PASS_EXISTING_METRIC_RULES','SUPPORTED','ESTIMABLE_EXISTING_FEATURE','DETECTED','SOURCE_VERIFIED','REPRODUCED_RECORDED_PROCESSING','VALID_R6_STORED','EVIDENCE_ADJUDICATED_EXPLICIT_ACQUISITION_CROSSWALK','AUTHORIZED_SOURCE_REPAIR','AUTHORIZED_ACQUISITION_RECOVERY','RECOVERED_RECORDED_ASSIGNMENT_INPUT_EXACT_DAT_IDENTITY','GENUINE_HISTORICAL_ASSIGNMENT_VOLTAGE_RECOVERED_FROM_DAT','CONDITIONAL_ANIMAL_AND_REFERENCE_BOOTSTRAP','AT_LEAST_80_PERCENT_VALID'} or s.startswith('ESTIMATED_'):
        return '',False,'No omitted scientific value is implied; inspect which plotted item (point, interval or trajectory) is expected.'
    if 'OUTSIDE_TRAINING_SUPPORT' in s or 'OUT_OF_SUPPORT' in s:
        cats.append('REFERENCE_LOAD_OUT_OF_SUPPORT')
    if any(x in s for x in ['N_LT_2','REFIT','UNCERTAINTY','INSUFFICIENT_REFERENCE','REFERENCE_TRAINING','INSUFFICIENT_CONTROLS']):
        cats.append('INSUFFICIENT_REFERENCE_UNCERTAINTY')
    if any(x in s for x in ['FEWER_THAN_3','MISSING_EQUAL100','ALL_THREE','INSUFFICIENT_PROTOCOL','NO_VALID_PROTOCOL','REQUIRES_THREE','NOT_ENOUGH_PROTOCOL','FEWER_THAN_THREE']):
        cats.append('INSUFFICIENT_VALID_PROTOCOLS')
    if any(x in s for x in ['NO_SIGNIFICANT_UNDERSHOOT','UNDERSHOOT_NOT_DETECTED','UNDERSHOOT_ABSENT','NO_UNDERSHOOT_DETECTED','NOT_DETECTED']):
        cats.append('UNDERSHOOT_NOT_DETECTED')
    if any(x in s for x in ['MISMATCH','UNRESOLVED','SOURCE_IDENTITY','SOURCE_NOT','TRANSFORMATION_NOT','REPLAY','DUPLICATE','WRONG_REPEAT','WRONG_INPUT','SOURCE_REJECT','UNVERIFIED_SOURCE','UNSUPPORTED_SOURCE','NO_RECORDED','SOURCE_FAILED','SOURCE_EDIT','NO_ADMITTED_RECORDED_SOURCE']):
        cats.append('SOURCE_STATE_UNRESOLVED')
    if any(x in s for x in ['LOW_OR_UNKNOWN_SNR','LOW_RAW_SNR','INVALID_','AUC_','TAU_','LANDMARK','QC_FAILED','NONPOSITIVE','SIGNAL_TOO','OBSERVATION','WINDOW_INCOMPLETE','END_STATE','SNR_BELOW','UNKNOWN_UNDERSHOOT','POOR_OR_UNKNOWN_FIT_QUALITY']):
        cats.append('METRIC_QC_FAILED')
    if s and all(part in PIDS for part in s.replace('HZ','Hz').replace('S','s').split(';')):
        return 'INSUFFICIENT_VALID_PROTOCOLS',True,'Named missing protocol list; attach source or metric cause from the exact trial intersection.'
    if s in {'INELIGIBLE','UNKNOWN'}:
        return '',True,'Status alone is insufficient; use the exact Reason and metric/source context.'
    if 'NO_COMMON' in s or 'NO_JOINT' in s or 'EMPTY' in s or 'NO_ELIGIBLE' in s or 'METRIC_QC_OR_SOURCE' in s:
        return ';'.join(dict.fromkeys(cats)),True,'Resolve exact contributing protocol/trial source and metric reasons; do not infer acquisition absence or export loss from this aggregate status.'
    if not cats:
        return '',True,'Requires exact upstream source/metric/selection/export context; generic missingness is not a scientific cause.'
    return ';'.join(dict.fromkeys(cats)),False,'Multiple causal categories may coexist; point eligibility and interval estimability are separate items.'


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--r9',type=Path,required=True);p.add_argument('--r9a',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();a.output.mkdir(parents=True,exist_ok=True)
    files={'Features':a.r9/'05_corrected_database/trial_features.csv',
           'Eligibility':a.r9/'05_corrected_database/per_trial_metric_eligibility.csv',
           'Sources':a.r9/'03_supported_extension/source_decision_ledger.csv',
           'Equal100':a.r9a/'equal100/animal_equal100_challenge_fits.csv',
           'SelectedEqual100':a.r9a/'equal100/selected_equal100_protocols.csv',
           'Scalar':a.r9/'05_corrected_database/animal_protocol_metrics.csv',
           'Reference':a.r9/'07_matched_reference/final/protocol_resilience_residuals.csv',
           'Vulnerability':a.r9/'07_matched_reference/final/animal_vulnerability_slopes.csv',
           'RefGroups':a.r9a/'reference/protocol_reference_group_contrasts.csv'}
    tables={name:pd.read_csv(path,dtype={'DateCode':str},low_memory=False) for name,path in files.items()}
    e,f,l,eq,points=[tables[n] for n in ['Eligibility','Features','Sources','Equal100','SelectedEqual100']]
    gaps=eq[eq.Domain.eq('HistoricalAppliedK')&eq.Model.eq('Robustness')&~eq.FitStatus.eq('ESTIMATED')]
    assert len(gaps)==8 and set(zip(gaps.AnimalID,gaps.Region))==set(CASES),'Expected exact eight gap identities'
    case_rows=[];protocol_rows=[];trial_rows=[];allq=[]
    for _,g in gaps.iterrows():
        cat,sub,detail=CASES[(g.AnimalID,g.Region)]
        src=l[l.AnimalID.eq(g.AnimalID)&l.Region.eq(g.Region)&l.Domain.eq('HistoricalAppliedK')]
        sourcepaths=sorted(set(src.SourceFile.dropna()))
        case_rows.append({k:g[k] for k in ID}|dict(FitStatus=g.FitStatus,RequiredProtocols=';'.join(PIDS),
             AvailableProtocolPoints=int(g.NProtocolPoints),MissingProtocols=g.MissingEqual100Protocols,
             OmissionCategory=cat,OmissionSubtype=sub,ExactOutcome=detail,
             AcquisitionAbsenceEstablished=False,SourceFilesJSON=json.dumps(sourcepaths),
             SourceFilesExist=bool(sourcepaths) and all(Path(x).is_file() for x in sourcepaths),
             ScientificAdmissionChanged=False,ConditionalSensitivityCreated=False))
        for pid in PIDS:
            q=e[e.AnimalID.eq(g.AnimalID)&e.Region.eq(g.Region)&e.Domain.eq('HistoricalAppliedK')&e.ProtocolID.eq(pid)&e.Metric.isin(['PeakAmplitude','EF_AccumulationOverClearance'])]
            peak=q[q.Metric.eq('PeakAmplitude')&q.Eligible];ef=q[q.Metric.eq('EF_AccumulationOverClearance')&q.Eligible]
            common=sorted(set(peak.Repeat)&set(ef.Repeat))
            pp=points[points.AnimalID.eq(g.AnimalID)&points.Region.eq(g.Region)&points.Domain.eq('HistoricalAppliedK')&points.ProtocolID.eq(pid)&points.Model.eq('Robustness')]
            assert len(pp)==1 and int(pp.NEligibleTrials.iloc[0])==len(common)
            recorded='' if pd.isna(pp.RepeatIDsUsed.iloc[0]) else str(pp.RepeatIDsUsed.iloc[0])
            assert recorded==';'.join(map(str,common))
            protocol_rows.append({k:g[k] for k in ID}|dict(ProtocolID=pid,NTrialMetricRows=len(q),
                PeakEligibleRepeats=';'.join(map(str,sorted(peak.Repeat))),EFEligibleRepeats=';'.join(map(str,sorted(ef.Repeat))),
                CommonEligibleRepeats=';'.join(map(str,common)),NCommonEligibleTrials=len(common),
                PointEligible=bool(common),SelectedRepeatIDs=recorded,
                RejectionReasonsJSON=json.dumps(q.loc[~q.Eligible,['Repeat','Metric','Reason']].to_dict('records'))))
            allq.append(q)
            for _,row in f[f.AnimalID.eq(g.AnimalID)&f.Region.eq(g.Region)&f.Domain.eq('HistoricalAppliedK')&f.ProtocolID.eq(pid)].iterrows():
                v=q[q.Repeat.eq(row.Repeat)].set_index('Metric')
                fields=ID+['ProtocolID','Repeat','PXPWave','SourceFile','SourceSHA256','SourceWaveSHA256','SourceDecision',
                      'HistoricalTransformationReproduced','SourceIdentityVerified','ExtractionStatus','PeakAmplitude','RawSNR',
                      'StimOnset_s','StimOffset_s','TraceEnd_s','PeakTime_s','RiseLowTime_25_75_s','RiseHighTime_25_75_s',
                      'DecayHighTime_25_75_s','DecayLowTime_25_75_s','RiseTime_25_75_s','DecayTime_75_25_s',
                      'EF_AccumulationOverClearance','TauDecay_s','TauFit_R2','QCStatusAutomated','AutomatedQCFlags',
                      'BaselineNoiseRaw_MAD_hKU','BaselineNoiseFiltered_MAD_hKU','BaselineDriftCorrected','CalibrationExpression','HistoryEvent']
                out={k:row.get(k,np.nan) for k in fields}
                out.update(PeakEligible=bool(v.loc['PeakAmplitude','Eligible']) if 'PeakAmplitude' in v.index else False,
                    EFEligible=bool(v.loc['EF_AccumulationOverClearance','Eligible']) if 'EF_AccumulationOverClearance' in v.index else False,
                    PeakReason=v.loc['PeakAmplitude','Reason'] if 'PeakAmplitude' in v.index else 'TRIAL_METRIC_RECORD_ABSENT',
                    EFReason=v.loc['EF_AccumulationOverClearance','Reason'] if 'EF_AccumulationOverClearance' in v.index else 'TRIAL_METRIC_RECORD_ABSENT',
                    SNRRequired=5.,Decay25Threshold_hKU=.25*row.PeakAmplitude,
                    Decay75Threshold_hKU=.75*row.PeakAmplitude,FiveSigmaSignalThreshold_hKU=5*row.get('BaselineNoiseFiltered_MAD_hKU',np.nan))
                trial_rows.append(out)
    pd.DataFrame(case_rows).to_csv(a.output/'EIGHT_HISTORICAL_EQUAL100_GAPS.csv',index=False)
    pd.DataFrame(protocol_rows).to_csv(a.output/'EIGHT_GAPS_PROTOCOL_COMMON_TRIALS.csv',index=False)
    pd.DataFrame(trial_rows).to_csv(a.output/'EIGHT_GAPS_TRIAL_FEATURES.csv',index=False)
    pd.concat(allq,ignore_index=True).to_csv(a.output/'EIGHT_GAPS_EXACT_PEAK_EF_ELIGIBILITY.csv',index=False)
    qc=[('250327','VH','5Hz_20s'),('250211','VH','2.5Hz_40s'),('250402','VH','2.5Hz_40s'),('250127','DH','10Hz_10s')]
    trials=pd.DataFrame(trial_rows)
    mask=np.zeros(len(trials),bool)
    for date,reg,pid in qc:mask |= trials.DateCode.eq(date)&trials.Region.eq(reg)&trials.ProtocolID.eq(pid)
    assert mask.sum()==8
    trials[mask].to_csv(a.output/'TARGETED_PROCESSED_QC_TRIAL_REQUIREMENTS.csv',index=False)
    vocab=[]
    for name,cols in [('Eligibility',['Reason','EligibilityStatus']),('Sources',['SourceDecision','ReconstructionStatus']),
      ('Scalar',['MissingReason']),('Equal100',['FitStatus','MissingEqual100Protocols']),
      ('Reference',['ReferenceStatus']),('Vulnerability',['VulnerabilityStatus']),('RefGroups',['InferenceStatus','BootstrapPrecisionStatus'])]:
        for col in cols:
            if col not in tables[name]:continue
            for reason,n in tables[name][col].fillna('').astype(str).value_counts().items():
                cats,context,rule=reason_rule(reason)
                vocab.append(dict(SourceTable=name,SourceField=col,ExactReason=reason,RowsWithReason=int(n),
                    OmissionCategories=cats,UpstreamContextRequired=context,MappingRule=rule))
    pd.DataFrame(vocab).to_csv(a.output/'EXACT_OMISSION_REASON_VOCABULARY.csv',index=False)
    manifest=[dict(Table=n,Path=str(p.resolve()),SHA256=hashlib.sha256(p.read_bytes()).hexdigest()) for n,p in files.items()]
    pd.DataFrame(manifest).to_csv(a.output/'INPUT_SHA256.csv',index=False)
    summary=dict(Status='PASS_EXACT_EIGHT_FROZEN_GAPS',GapRows=len(case_rows),ProtocolRows=len(protocol_rows),
        TrialRows=len(trials),TargetedQCTrials=8,NoCrossRepeatPredictorResponseJoin=True,
        NoSourceOrQCChange=True,NoRawReading=True,NoNewSensitivity=True,
        SourcesAbsentNotInferredFromMissingState=True,PhysicalCalibrationCertified=False)
    (a.output/'STATUS.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))


if __name__=='__main__':main()
