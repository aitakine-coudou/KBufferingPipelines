#!/usr/bin/env python3
"""Bounded release review of the missing 250424 VH historical inputs.

Reads one original PXP and established R9 evidence; never fits a calibration,
changes a feature, or promotes the conditional waveform candidate.
"""
from pathlib import Path
import argparse,hashlib,json,re,sys
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[3]
sys.path[:0]=[str(ROOT/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src'),str(Path(__file__).parent)]
from extract_population_r9 import read_source,array_sha
from kbuffer_full.protocols import parse_standard_wave_name
from kbuffer_full.applied_calibration import Journal


def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
    return h.hexdigest()


def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--r9',type=Path,required=True)
    ap.add_argument('--output',type=Path,required=True);args=ap.parse_args()
    args.output.mkdir(parents=True,exist_ok=False)
    pxp=ROOT/'Kabeer_data/Epileptic Experiment/ZT15/250424/250424_ZT15_Pilo_Experiment.pxp'
    old=args.r9/'05_corrected_database'
    t=pd.read_csv(old/'trial_features.csv',dtype={'DateCode':str},low_memory=False)
    selected=t[t.AnimalID.eq('Epileptic_ZT15_250424')&t.Region.eq('VH')]
    assert selected.PXPFileSHA256.dropna().eq(sha(pxp)).all()
    waves,meta,objects,history,errors,duplicates=read_source(pxp)
    j=Journal(history);rows=[]
    for r in selected[selected.Domain.eq('VoltagePXP')&selected.ProtocolID.isin(['5Hz_20s','2.5Hz_40s'])].to_dict('records'):
        name=r['PXPWave'];a=waves[name].astype(float)
        assert array_sha(a)==r['SourceWaveSHA256']
        key=parse_standard_wave_name(name.split(':')[-1]);assert key and key.repeat==r['Repeat'] and key.protocol_id==r['ProtocolID']
        leaf=name.removeprefix('root:')
        operations=[dict(Line=n.line,Kind=n.kind,Command=n.command) for n in j.nodes if n.name==leaf]
        outputs=[n for n in j.nodes if n.kind=='EXPR' and n.meta.get('SensorCalibration') and
                 any(x.split(':')[-1]==leaf for x in n.meta.get('InputNames',[]))]
        stored=[]
        for w in waves:
            k=parse_standard_wave_name(w.split(':')[-1])
            if k and k.domain=='ExactHistoricalK' and k.region=='VH' and k.protocol_id==key.protocol_id and k.repeat==key.repeat:stored.append(w)
        assert not outputs and not stored
        rows.append({k:r[k] for k in ['AnimalID','Region','ProtocolID','Repeat','PXPWave']}|
            dict(VoltageArraySHA256=array_sha(a),PXPVoltageUnits=meta[name]['Units'],PXPTimeUnits=meta[name]['AxisUnits'],
                 SamplingHz=meta[name]['SamplingHz'],StoredHistoricalOutputs=len(stored),RecordedSensorAssignments=len(outputs),
                 OperationsJSON=json.dumps(operations),PrimaryHistoricalAdmission=False,
                 Reason='NO_RECORDED_LOW_FREQUENCY_SENSOR_ASSIGNMENT_OR_ESTABLISHED_CALIBRATION_INPUT_REFERENCE'))
    assert len(rows)==4
    pd.DataFrame(rows).to_csv(args.output/'low_frequency_source_history.csv',index=False)
    evidence=args.r9/'qualified_250424_shape_candidate'
    candidate=pd.read_csv(evidence/'candidate_metric_qc_and_invariance.csv')
    assert len(candidate)==28 and candidate.Eligible.eq(False).all() and candidate.PrimaryAdmission.eq(False).all()
    assert candidate.Domain.eq('QualifiedHistoricalCandidate').all()
    diag=pd.read_csv(evidence/'fixed_affine_invariance_diagnostics.csv')
    recomputed=np.isfinite(diag.CurrentZeroValue)&np.isfinite(diag.FixedPlus0p01VDiagnosticValue)&np.isclose(
        diag.CurrentZeroValue,diag.FixedPlus0p01VDiagnosticValue,rtol=1e-5,atol=1e-7)
    assert (recomputed==diag.InvariantWithinR7Tolerance).all()
    diag.to_csv(args.output/'preserved_conditional_invariance_evidence.csv',index=False)
    # The archived label MATCHED_FIXED_UNIT_GAIN describes the diagnostic setup,
    # not an allclose acceptance result. Keep actual numerical evidence visible.
    gain=pd.read_csv(args.r9/'additional_source_identity_evidence/250424_fixed_unit_gain_checks.csv')
    native=pd.read_csv(args.r9/'additional_source_identity_evidence/250424_native_fixed_10Hz_export_checks.csv')
    gain['AcceptanceInterpretation']='FIXED_GAIN_DIAGNOSTIC_ONLY_NO_WAVEFORM_TRANSFER_CERTIFICATION'
    gain.to_csv(args.output/'fixed_gain_diagnostic_interpretation.csv',index=False)
    native.to_csv(args.output/'preserved_native_filter_diagnostic.csv',index=False)
    h=t[t.Domain.eq('HistoricalAppliedK')&t.AnimalID.eq('Epileptic_ZT15_250424')&t.Region.eq('VH')]
    assert h.ProtocolID.isin(['10Hz_10s','10Hz_30s']).all() and len(h)==4
    for n in ['PhysicalAdmission','PhysicalCalibrationValidated','CalibrationValid']:
        assert selected[n].eq(False).all()
    status=dict(Status='NO_VERIFIED_PRIMARY_CORRECTION',MissingHistoricalProtocolTrials=4,
        Existing10HzHistoricalTrialsRetained=4,ExistingVoltageTrialsRetained=8,
        ConditionalCandidatePromoted=False,RawFilesChanged=False,R9Overwritten=False,
        PhysicalConcentrationCertified=False,
        RemainingQuestion='For VH K2, provide the actual pre-calibration zero/reference and processing state for the5Hz20/2.5Hz40 voltage, or preserved calibrated output/XY export that establishes it. Same-session equation alone does not establish those missing input states.',
        Evidence={'PXP':str(pxp),'PXP_SHA256':sha(pxp),'R9ConditionalLineageSHA256':sha(evidence/'LINEAGE.json'),
          'HistoryLineCount':len(history.splitlines()),'ParseWarningCount':len(errors),'DuplicateFullPaths':len(duplicates)},
        NativeFixedFilterResidualRMSEMax=float(native.ResidualRMSE.max()),
        DiagnosticRawDerivativeCorrelationRange=[float(gain.Correlation.min()),float(gain.Correlation.max())])
    (args.output/'STATUS.json').write_text(json.dumps(status,indent=2));print(json.dumps(status,indent=2))
    (args.output/'REVIEW.md').write_text('''# 250424 VH low-frequency release review

No independently verified primary correction is supported. The original PXP was reread and its byte hash and all four selected low-frequency voltage hashes agree with R9. The actual history contains their imports/renames and several2.5-Hz background subtractions, but no5-Hz/2.5-Hz VH sensor-calibration assignment or stored calibrated output. Existing four10-Hz outputs and all eight valid voltage identities remain available.

The K2 expression documented at the10-Hz assignments does not identify the missing low-frequency input reference. The5-Hz candidate is preserved outside primary ingress. Actual fixed-offset invariance comparisons were independently rechecked; conditional passes cannot establish its absent historical input state, and strict failures remain failures. No concentration, gain or filter was fitted to Excel or tissue peaks.

The archived `MATCHED_FIXED_UNIT_GAIN` label describes a diagnostic method, not waveform-transfer validation. Its actual correlations/errors and the separate native-filter residuals do not satisfy the established full-waveform reconstruction contract. The release reports them as diagnostics, without promoting their label into a verification flag.

All four missing historical primary trial states remain explicit NA. No downstream numerical result is changed. A preserved correctly referenced K output or an explicit acquisition processing/reference record for these low-frequency inputs is the specific evidence needed; a universal RLT decoder or another full pipeline run is unnecessary.
''')


if __name__=='__main__':main()
