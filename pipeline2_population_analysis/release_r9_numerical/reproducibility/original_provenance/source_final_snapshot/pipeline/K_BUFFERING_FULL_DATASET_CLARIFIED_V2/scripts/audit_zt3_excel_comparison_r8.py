"""Independent Excel-definition audit of accepted R6/R7 states, never mM admission.

The only fitted parameters are decay features of saved waveforms on recorded
Igor fit windows. Sensor coefficients, gains and references are never fitted.
"""
from pathlib import Path
import argparse,hashlib,json,re,sys
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar

ROOT=Path(__file__).resolve().parents[3]
BASE=ROOT/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE'
sys.path.insert(0,str(BASE/'src'))
from kbuffer_full.applied_calibration import Journal,evaluate,NUM
from kbuffer_full.protocols import parse_standard_wave_name
from reconstruct_applied_calibration import inspect_file

R6=BASE/'runs/pipeline2_applied_calibration_r6_20261015T191034Z'
R7=BASE/'runs/pipeline2_historical_zt3_r7_20261015T225308Z'
KEY=['AnimalID','Region','ProtocolID','Repeat']

def identity(name):
    """A preserved smoothing copy is a processing state of the same trial."""
    leaf=name.strip(" '\"").split(':')[-1]
    return parse_standard_wave_name(re.sub(r'_smth$','',leaf))

def history_measurements(history):
    lines=history.splitlines();out=[]
    for i,line in enumerate(lines):
        m=re.search(r'\b(WaveStats|CurveFit)(?:/[^ ]+)*\s+(.+)',line)
        if not m:continue
        j=i+1
        while j<len(lines) and not lines[j].startswith('\ufffd'):j+=1
        block='\n'.join(lines[i:j]);kind,args=m.groups()
        row={'Kind':kind,'HistoryLine':i+1,'Command':line,'RecordedBlock':block}
        if kind=='WaveStats':
            row['Wave']=args.split()[-1].strip(" '\"")
        else:
            f=re.match(r'(\w+),\s*([^\[]+)\[(\d+),(\d+)\]',args)
            if not f:continue
            row.update(FitFunction=f[1],Wave=f[2].strip(" '\""),Start=int(f[3]),End=int(f[4]))
            tau=re.search(r'\btau\s*=\s*('+NUM+')',block)
            if tau:row['RecordedTau']=float(tau[1])
        for k,v in re.findall(r'\b(V_\w+)\s*=\s*('+NUM+')',block):row[k]=float(v)
        key=identity(row['Wave'])
        if key:
            row.update(Region=key.region,ProtocolID=key.protocol_id,Repeat=key.repeat)
            out.append(row)
    return out

def fit_decay(y,start,end,fs=100.):
    """Unweighted offset exponential, identical model to exp_XOffset.

    Offset and amplitude are solved linearly for each positive tau. A broad
    numerical search bound is exposed, not substituted for scientific QC.
    """
    if start<0 or end>=len(y) or end-start<5:return np.nan,np.nan,'WINDOW_UNAVAILABLE'
    q=np.asarray(y[start:end+1],float);t=np.arange(len(q))/fs
    def solve(logtau,full=False):
        e=np.exp(-t/np.exp(logtau));ec=e-e.mean();qc=q-q.mean()
        amp=np.dot(ec,qc)/np.dot(ec,ec);offset=q.mean()-amp*e.mean()
        residual=q-(offset+amp*e);sse=float(np.dot(residual,residual))
        return (sse,offset,amp) if full else sse
    result=minimize_scalar(solve,bounds=(np.log(.001),np.log(1e6)),method='bounded',options={'xatol':1e-9})
    tau=float(np.exp(result.x));sse,_,_=solve(result.x,True)
    status='NUMERICAL_FIT' if result.success and .00101<tau<.99e6 else 'NUMERICAL_BOUNDARY_OR_FAILURE'
    return tau,sse,status

def safe_relative(value,reference):
    return abs(value-reference)/abs(reference) if np.isfinite(reference) and reference!=0 else np.nan

def main(run,out):
    out.mkdir(exist_ok=False)
    ledger=pd.read_csv(R7/'18_delivery/SOURCE_DECISION_LEDGER.csv',dtype={'DateCode':str})
    feature=pd.read_csv(R7/'21_source_interfaces/historical_trial_features.csv',dtype={'DateCode':str})
    arrays=np.load(R7/'11_precision_explicit_trial_features/selected_and_original_waveforms.npz')
    lineage=json.loads((R6/'14_delivery/per_wave_detailed_lineage.json').read_text())
    compact=pd.read_csv(R6/'14_delivery/per_wave_applied_calibration.csv')
    events=[];candidates=[];measurements=[];wavearrays={};inputs=[];windowfits=[]
    for animal,group in ledger.groupby('AnimalID',sort=True):
        path=Path(group.SelectedSourceDataFile.iloc[0])
        # Recovery row is DAT; choose this animal's unchanged authoritative PXP.
        path=Path(feature[feature.AnimalID.eq(animal)].PXPFile.iloc[0])
        assert hashlib.sha256(path.read_bytes()).hexdigest()==feature[feature.AnimalID.eq(animal)].PXPFileSHA256.iloc[0]
        waves,meta,history,_=inspect_file(path)
        journal=Journal(history);journal.use_inferred_smooth100_box7x10();journal.anchor(waves);journal.solve()
        he=history_measurements(history)
        for event in he:
            prior=[i for i,n in enumerate(journal.nodes) if n.name.split(':')[-1]==event['Wave'].split(':')[-1] and n.line<event['HistoryLine']]
            event['StateNodeID']=prior[-1] if prior else None
        events.extend(dict(AnimalID=animal,HistorySource=str(R6/'01_inventory'/animal/'history.txt'),**x) for x in he)
        inputs.append({'Path':str(path),'SHA256':hashlib.sha256(path.read_bytes()).hexdigest(),'Role':'PXP_READ_ONLY'})
        for row in group.to_dict('records'):
            ident={k:row[k] for k in ['Condition','ZT','DateCode',*KEY]};ident['Repeat']=int(ident['Repeat'])
            output=row['OriginalStoredWave'];leaf=output.split(':')[-1];prefix=animal+'__'+leaf
            detail=next(x for x in lineage if x['AnimalID']==animal and x['OutputWave']==output)
            provenance=compact[(compact.AnimalID.eq(animal))&compact.OutputWave.eq(output)].iloc[0].to_dict()
            ev=[e for e in he if (e['Region'],e['ProtocolID'],e['Repeat'])==(ident['Region'],ident['ProtocolID'],ident['Repeat']) and e['Wave'].split(':')[-1]==leaf]
            onset=10. if row['DateCode']=='230925' else 30.
            duration={'2.5Hz_40s':40.,'5Hz_20s':20.,'10Hz_10s':10.,'10Hz_30s':30.}[row['ProtocolID']]
            # Historical late maxima remain audit measurements even if R7's
            # evoked-response window/QC would reject them. Never trim to Excel.
            stats=[e for e in ev if e['Kind']=='WaveStats' and onset<=e.get('V_maxloc',-1) and e.get('V_startRow',1e9)<=100*(onset+duration)]
            stat=stats[-1] if stats else None
            fits=[e for e in ev if e['Kind']=='CurveFit' and e.get('FitFunction')=='exp_XOffset']
            fit=fits[-1] if fits else None
            local=[]
            def add(cid,value,role,sourceok,expression,line=None,post='',reproduced=False,node=None):
                if value is None or len(value)!=len(arrays[prefix+'__selected']):return
                state={**ident,'CandidateID':cid,'CandidateRole':role,'SourceIdentityVerified':bool(sourceok),'CalibrationExpression':expression,'CalibrationHistoryLine':line,'PostCalibrationOperations':post,'PXPFile':str(path),'PXPFileSHA256':inputs[-1]['SHA256'],'OutputWave':output,'R6HistoryEvent':provenance['HistoryEvent'],'R6InputCoordinateTransformation':provenance['InputCoordinateTransformation'],'AcquisitionProvenance':provenance['InputSource'],'AcquisitionChannel':provenance['Channel'],'HistoricalWaveformReproduced':bool(reproduced),'DerivedTransformationVerified':bool(row['SelectedDerivedTransformationVerified']) if cid=='R7_SELECTED' else False,'R7SourceDecision':row['SourceDecision'],'R7PeakEligible':row['PeakAmplitude_Eligible'],'R7TauEligible':row['TauDecay_s_Eligible'],'PhysicalCalibrationValidated':False,'PhysicalUncertainty':'CALIBRATION_SOLUTION_REFERENCE_AND_TRANSFER_NOT_INDEPENDENTLY_CERTIFIED'}
                state['StateNodeID']=node
                state['SelectedSourceDataFile']=row['SelectedSourceDataFile'] if cid=='R7_SELECTED' else str(path)
                state['SelectedSourceDataFileSHA256']=row['SelectedSourceDataFileSHA256'] if cid=='R7_SELECTED' else inputs[-1]['SHA256']
                if cid=='R7_SELECTED' and row['SelectedDerivedTransformationVerified']:
                    state['RejectedOriginalR6HistoryEvent']=state.pop('R6HistoryEvent')
                    state['RejectedOriginalInputCoordinateTransformation']=state.pop('R6InputCoordinateTransformation')
                    state['AcquisitionProvenance']=row['ParentEvidence']
                    state['AcquisitionChannel']='DAT_ADC3_V_FIXED_G9' if row['ProtocolID']=='10Hz_10s' else 'R7_REPEAT2_PXP_VOLTAGE_BOTH_POLYNOMIAL_TERMS'
                    state['R7DerivedLineage']=str(R7/'18_delivery/CORRECTED_OUTPUT_LINEAGE.json')
                local.append((state,np.asarray(value,float)))
            selected=arrays[prefix+'__selected'];original=arrays[prefix+'__original']
            finalnode=journal.symbols.get(output.removeprefix('root:'))
            add('R7_SELECTED',selected,'ADJUDICATED_REFERENCE',True,row['SelectedExpression'],post=provenance['PostCalibrationOperations'],reproduced=row['SelectedTransformationReproduced'],node=finalnode if row['SelectedTransformationReproduced'] else None)
            if not np.array_equal(selected,original):add('REJECTED_ORIGINAL',original,'REJECTED_SOURCE_AUDIT_ONLY',False,row['OriginalExpression'],reproduced=True)
            cal=detail['CalibrationEvents'][-1]
            if journal.nodes[cal['NodeID']].value is not None:
                val=journal.nodes[cal['NodeID']].value
                if not np.allclose(val,original,rtol=0,atol=1e-8):add('RECORDED_ASSIGNMENT_BEFORE_POSTOPS',val,'RECORDED_PROCESSING_STATE',row['OriginalSourceIdentityVerified'],cal['Expression'],cal['Line'])
            for i,n in enumerate(journal.nodes):
                k=identity(n.name)
                if not k or (k.region,k.protocol_id,k.repeat)!=(ident['Region'],ident['ProtocolID'],ident['Repeat']):continue
                if n.meta.get('SensorCalibration') and i!=cal['NodeID'] and n.value is not None:
                    sourcekeys=[identity(s) for s in n.meta['InputNames']]
                    good=all(s and (s.region,s.protocol_id,s.repeat)==(k.region,k.protocol_id,k.repeat) for s in sourcekeys)
                    add('RECORDED_ASSIGNMENT_NODE_'+str(i),n.value,'SUPERSEDED_RECORDED_STATE' if good else 'REJECTED_SOURCE_AUDIT_ONLY',good,n.meta['Expression'],n.line,node=i)
                elif n.name.split(':')[-1].startswith('K_') and n.kind in {'SMOOTH','AFFINE','COPY'} and n.value is not None:
                    ca=[journal.nodes[z] for z in journal.ancestors(i) if journal.nodes[z].meta.get('SensorCalibration')]
                    if ca:
                        cs=ca[-1];ks=[identity(s) for s in cs.meta['InputNames']]
                        good=all(s and (s.region,s.protocol_id,s.repeat)==(k.region,k.protocol_id,k.repeat) for s in ks)
                        add('RECORDED_PROCESSING_NODE_'+str(i),n.value,'RECORDED_PROCESSING_STATE' if good else 'REJECTED_SOURCE_AUDIT_ONLY',good,cs.meta['Expression'],cs.line,post=n.command,node=i)
            for name,value in waves.items():
                if name.split(':')[-1]==leaf+'_smth':add('PRESERVED_SMTH_COPY',value,'RECORDED_PROCESSING_COPY_NOT_NEW_TRIAL',True,cal['Expression'],post='ACTUAL_SAVED_SMTH_COPY',reproduced=True)
            if row['DateCode']=='250127' and row['Region']=='VH' and row['ProtocolID']=='10Hz_10s' and row['Repeat']==2:
                add('R7_SINGLE_DIVISION_SENSITIVITY',arrays['250127_VH10Hz10r2_single_division_sensitivity__historical'],'EVIDENCE_SUPPORTED_COUNTERFACTUAL_NOT_ADMITTED',True,'3.5*exp((10*V_saved)/0.172583)-0.0171067')
            # Candidate values never determine fit windows or source choices.
            for state,y in local:
                candidates.append(state);wavearrays[prefix+'__'+state['CandidateID']]=y
                own=[e for e in he if e.get('StateNodeID') is not None and e['StateNodeID']==state['StateNodeID']]
                ownstats=[e for e in own if e['Kind']=='WaveStats' and onset<=e.get('V_maxloc',-1) and e.get('V_startRow',1e9)<=100*(onset+duration)]
                ownfits=[e for e in own if e['Kind']=='CurveFit' and e.get('FitFunction')=='exp_XOffset']
                st=ownstats[-1] if ownstats else stat
                ft=ownfits[-1] if ownfits else fit
                lo=int(st['V_startRow']) if st else int(onset*100)
                hi=int(st['V_endRow']) if st else min(len(y)-1,int((onset+duration+10)*100))
                segment=y[lo:hi+1];peak=float(segment.max());peakpoint=lo+int(np.argmax(segment))
                baseline=float(np.mean(y[int(max(0,onset-10)*100):int((onset-1)*100)]))
                start=int(ft['Start']) if ft else None;end=int(ft['End']) if ft else None
                tau,sse,status=fit_decay(y,start,end) if ft else (np.nan,np.nan,'NO_RECORDED_FIT_WINDOW')
                if ft and ft.get('RecordedTau',1)<=0:status='ORIGINAL_NONDECAY_FIT;POSITIVE_DIAGNOSTIC_NOT_HISTORICAL_REPLAY'
                values={'TotalPeak':peak,'DeltaPeakFixed3p5':peak-3.5,'DeltaPeakMeasuredBaseline':peak-baseline,'MeasuredBaseline':baseline,'TimeToPeak':peakpoint/100.-onset,'TauDecay':tau}
                for metric,value in values.items():
                    definition=('HISTORICAL_EXPLICIT_FIT_WINDOW_POSITIVE_DECAY_DIAGNOSTIC' if metric=='TauDecay' and ft else 'NO_HISTORICAL_FIT_WINDOW') if metric=='TauDecay' else 'HISTORICAL_EXPLICIT_WAVESTATS_WINDOW_NO_EXTRA_FILTER' if st else 'FALLBACK_STIMULUS_WINDOW_NOT_HISTORICAL_REPLAY'
                    if metric in {'MeasuredBaseline','DeltaPeakMeasuredBaseline'}:definition+=';BASELINE_MEAN_ONSET_MINUS10_TO_MINUS1_DIAGNOSTIC'
                    measurements.append({**state,'Metric':metric,'ReconstructedValue':value,'ReconstructedUnits':'s' if metric in {'TimeToPeak','TauDecay'} else 'hKU','Definition':definition,'WindowStateMatched':bool(ownfits) if metric=='TauDecay' else bool(ownstats),'WindowStartPoint':start if metric=='TauDecay' else lo,'WindowEndPoint':end if metric=='TauDecay' else hi,'FeatureHistoryLine':ft['HistoryLine'] if metric=='TauDecay' and ft else st['HistoryLine'] if st else None,'FitStatus':status if metric=='TauDecay' else 'NOT_APPLICABLE','FitSSE':sse if metric=='TauDecay' else np.nan,'RecordedHistoryValue':ft.get('RecordedTau',np.nan) if metric=='TauDecay' and ft else st.get('V_max',np.nan) if metric=='TotalPeak' and st else np.nan})
                if state['CandidateID']=='R7_SELECTED':
                    for f in fits:
                        v,ss,st=fit_decay(y,f['Start'],f['End'])
                        if f.get('RecordedTau',1)<=0:st='ORIGINAL_NONDECAY_FIT;POSITIVE_DIAGNOSTIC_NOT_HISTORICAL_REPLAY'
                        windowfits.append({**ident,'FitHistoryLine':f['HistoryLine'],'Start':f['Start'],'End':f['End'],'RecordedTau':f.get('RecordedTau',np.nan),'RecomputedTau':v,'FitSSE':ss,'FitStatus':st,'ChosenByLatestHistoryRule':f is fit})
        print(animal,len(group),flush=True)
    pd.DataFrame(events).to_csv(out/'historical_measurement_events.csv',index=False)
    pd.DataFrame(candidates).to_csv(out/'candidate_waveform_provenance.csv',index=False)
    metrics=pd.DataFrame(measurements);metrics.to_csv(out/'candidate_metrics.csv',index=False)
    pd.DataFrame(windowfits).to_csv(out/'all_recorded_decay_windows.csv',index=False)
    pd.DataFrame(inputs).to_csv(out/'PXP_input_sha256.csv',index=False)
    np.savez_compressed(out/'candidate_waveforms.npz',**wavearrays)
    excel=pd.read_json(run/'02_structured_excel/trial_measurement_representations.json',dtype={'DateCode':str})
    excel=excel[excel.ProtocolID.ne('100Hz_1s') & excel.Metric.ne('BaselineFixed3p5Definition')]
    comparison=excel.merge(metrics,on=KEY+['Metric'],suffixes=('_Excel',''),validate='many_to_many')
    comparison['ExcelReferenceValue']=pd.to_numeric(comparison.CachedValue,errors='coerce')
    comparison['SignedNumericalDiscrepancy']=comparison.ReconstructedValue-comparison.ExcelReferenceValue
    comparison['AbsoluteNumericalDiscrepancy']=comparison.SignedNumericalDiscrepancy.abs()
    comparison['RelativeNumericalDiscrepancy']=comparison.AbsoluteNumericalDiscrepancy/comparison.ExcelReferenceValue.abs().replace(0,np.nan)
    comparison['DiscrepancyInterpretation']='NUMERICAL_HISTORICAL_AGREEMENT_ONLY_hKU_VS_EXCEL_NOMINAL_mM;TIMINGS_SECONDS'
    comparison['CandidateSelectedForR7']=comparison.CandidateID.eq('R7_SELECTED')
    comparison['SelectionJustification']=np.where(comparison.CandidateID.eq('R7_SELECTED'),'R7_SOURCE_ADJUDICATION_UNCHANGED_NOT_SELECTED_BY_EXCEL_ERROR','AUDIT_COMPARATOR_NOT_PROMOTED')
    comparison.to_csv(out/'calibration_comparison.csv',index=False)
    summary=comparison.groupby(['AnimalID','Region','CandidateID','Metric','Representation'],dropna=False).agg(Values=('ExcelReferenceValue','count'),MaxAbsoluteDiscrepancy=('AbsoluteNumericalDiscrepancy','max'),MedianAbsoluteDiscrepancy=('AbsoluteNumericalDiscrepancy','median'),MedianRelativeDiscrepancy=('RelativeNumericalDiscrepancy','median')).reset_index()
    summary.to_csv(out/'candidate_metric_discrepancy_summary.csv',index=False)

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--run',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True);args=parser.parse_args()
    main(args.run,args.output)
