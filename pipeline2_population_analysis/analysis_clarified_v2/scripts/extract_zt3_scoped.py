#!/usr/bin/env python3
"""Fresh ZT3 PXP extraction with source and metric evidence, no other-ZT reads."""
from pathlib import Path
import sys,argparse,json,re,hashlib
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[3]
BASE=ROOT/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE'
sys.path.insert(0,str(BASE/'src'))
from kbuffer_full import pipeline as p
from kbuffer_full.ingress import validate_manifest,authority
from kbuffer_full.protocols import WaveKey,PROTOCOLS
from kbuffer_full.scoped_zt3 import validate_scope
from kbuffer_full.calibration_contract import evaluate_expression,sha256_file
PRIMARY={'2.5Hz_40s','5Hz_20s','10Hz_10s','10Hz_30s'}

def source_evidence(w,history,notebook,date,region):
    """Certify the selected PXP voltage-wave identity, not DAT gain or mM."""
    name=re.escape(w.name)
    renames=re.findall(r"Rename\s+([^,;\r\n]+),\s*['\"]?"+name+r"['\"]?(?=\s|;|$)",history)
    link=';'.join(dict.fromkeys(x.strip() for x in renames))
    units=w.data_units=='V' and w.axis_units[0]=='s' and w.axis_delta[0]>0
    sensor=bool(re.search(r'K\s*(?:sensor|electrode)|sensor\s*K|K[1-9]',notebook,re.I))
    source=bool(link) and units and sensor
    preba=None;series=[]
    if date in {'240430','240502'}:
        for value in renames:
            m=re.search(r'_(\d+)_(\d+)_(\d+)_(\d+)$',value.strip("'\" "))
            if m:series.append(int(m.group(2)))
        # Both source notebooks explicitly place the first four primary
        # protocols/repeats in series 6,8,12,14,16,18,20,22 before Ba after 23.
        preba=bool(series) and set(series)<={6,8,12,14,16,18,20,22}
        source=source and preba and 'Barium added' in notebook
    return {'SourceVerified':source,'SourceVerificationScope':'AUTHORITATIVE_PXP_K_WAVE_HISTORY_UNITS_NOTEBOOK',
            'SourceRenameEvidence':link,'RawPXPUnits':w.data_units,'TimeUnits':w.axis_units[0],
            'NotebookSensorEvidence':sensor,'Sham':date in {'240430','240502'},
            'PreBariumVerified':preba,'AcquisitionSeries':';'.join(map(str,sorted(set(series)))),
            'SourceScaleID':f'PXP:{date}:{region}:V',
            'SourceScaleCaveat':'PXP voltage coordinate; independent acquisition gain certification is separate'}

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--manifest',type=Path,required=True)
    ap.add_argument('--output',type=Path,required=True);ap.add_argument('--audit-only',action='store_true')
    args=ap.parse_args();args.output.mkdir(parents=True,exist_ok=False)
    manifest=validate_manifest(pd.read_csv(args.manifest,dtype={'DateCode':str}))
    manifest=manifest[manifest.Include&manifest.ZT.eq(3)].copy();assert len(manifest)==13
    manifest.to_csv(args.output/'scoped_manifest.csv',index=False)
    timing=p.load_timing_overrides(BASE/'config/timing_overrides.csv')
    qc=p.load_manual_qc(BASE/'config/manual_qc.csv')
    policy=authority().set_index('AnimalID')
    rows=[];audits=[];equations=[];inputs=[];statuses=[]
    for row in manifest.to_dict('records'):
        date=str(row['DateCode']);animal=row['AnimalID'];condition=row['Condition']
        pxp,selection,_=p._authoritative_pxp(ROOT/'Kabeer_data',row)
        h=sha256_file(pxp);inputs.append({'AnimalID':animal,'Role':'PXP','Path':str(pxp),'SHA256':h})
        waves,duplicates,history,errors=p.read_pxp_selected(pxp)
        animal_out=args.output/animal;animal_out.mkdir()
        (animal_out/'pxp_history.txt').write_text(history)
        notes=list(pxp.parent.glob('Notebook*.docx'));note='\n'.join(p._read_docx_text(n) for n in notes)
        (animal_out/'notebook.txt').write_text(note)
        for n in notes:inputs.append({'AnimalID':animal,'Role':'NOTEBOOK','Path':str(n),'SHA256':sha256_file(n)})
        (animal_out/'parse_errors.json').write_text(json.dumps(errors,default=str,indent=2))
        for key,w in sorted(waves.items(),key=lambda a:str(a[0])):
            if key.domain!='VoltagePXP' or key.protocol_id not in PRIMARY:continue
            if key.region not in policy.loc[animal,'ExpectedRegions'].split(';'):raise ValueError('Unexpected region')
            evidence=source_evidence(w,history,note,date,key.region)
            ident=dict(Condition=condition,ZT=3,DateCode=date,AnimalID=animal,Region=key.region,
                       ProtocolID=key.protocol_id,Repeat=key.repeat,Domain='VoltagePXP')
            meta=PROTOCOLS[key.protocol_id]
            y=np.asarray(w.data,float).squeeze();t=w.x_values()
            source={**ident,**evidence,'PXPFile':str(pxp),'PXPFileSHA256':h,'PXPWave':w.full_path,
                    'PXPWaveCandidates':';'.join(duplicates.get(key,[])),'Units':'V',
                    'SourceType':'PXP_RAW_FALLBACK','SourceSelectionReason':selection,
                    'SourceWaveSHA256':hashlib.sha256(np.ascontiguousarray(y).tobytes()).hexdigest()}
            audits.append(source|{'Samples':len(y),'SamplingHz':1/w.axis_delta[0]})
            # Historical equation comparison is independent of physical calibration.
            stored=waves.get(WaveKey('ExactHistoricalK',key.region,key.protocol_id,key.repeat))
            if stored is not None:
                sy=np.asarray(stored.data,float).squeeze();seen=set()
                for line in history.splitlines():
                    clean=line.lstrip(' \t\r\xef\xbb\xbf�')
                    m=re.search(r"(?:^|;)\s*"+re.escape(stored.name)+r"\s*=\s*(.+?)(?:;|$)",clean)
                    if not m:continue
                    expr=m.group(1).strip()
                    if expr in seen:continue
                    seen.add(expr)
                    transformed=expr.replace("'"+w.name+"'",'V').replace('"'+w.name+'"','V')
                    transformed=re.sub(r'(?<![A-Za-z_0-9])'+re.escape(w.name)+r'(?![A-Za-z_0-9])','V',transformed)
                    result=dict(ident,HistoricalExpression=expr,ExpressionInPXPVoltage=transformed,
                                StoredWave=stored.full_path,CalibrationState='UNRESOLVED',
                                PhysicalCalibrationValidated=False)
                    try:
                        expected=evaluate_expression(transformed,y)
                        if expected.shape!=sy.shape:raise ValueError('Stored/raw shape mismatch')
                        delta=expected-sy
                        result.update(MaxAbsoluteError=float(np.max(np.abs(delta))),
                                      RMSE=float(np.sqrt(np.mean(delta**2))),
                                      CalibrationState='HISTORICAL_PROCESSING_REPRODUCED'
                                      if np.allclose(expected,sy,rtol=3e-6,atol=3e-6) else 'HISTORICAL_PROCESSING_NOT_REPRODUCED')
                    except Exception as exc:result['Error']=str(exc)
                    equations.append(result)
            if args.audit_only:continue
            onset=timing.get((condition,3,date,key.region,key.protocol_id),float(row.get('DefaultStimOnset_s',30)))
            cfg=p.make_config(ROOT/'Kabeer_data',animal_out,onset,key.protocol_id)
            action,reason=p._manual_qc_action(qc,condition,3,date,key.region,key.protocol_id,key.repeat)
            try:feat=p.feature_row(t,y,cfg);status='SUCCESS';error=''
            except Exception as exc:feat={};status='FAILED';error=f'{type(exc).__name__}: {exc}'
            strict=status=='SUCCESS' and bool(feat.get('PrimaryUsableAutomated',False)) and action!='EXCLUDE'
            sensitivity=p._pxp_smoothing_evidence(t,y,cfg,feat) if date=='230925' and status=='SUCCESS' else {}
            rows.append(source|dict(ProtocolFamily=meta['family'],FrequencyHz=meta['frequency'],
                 NominalPulses=meta['pulses'],StimDuration_s=meta['duration'],ManualQCAction=action or '',
                 ManualQCReason=reason or '',ExtractionStatus=status,ExtractionError=error,
                 StrictEvokedSelected=strict,ExtensionUsable=strict)|feat|sensitivity)
        statuses.append({'AnimalID':animal,'SourceVerified':sum(a['SourceVerified'] for a in audits if a['AnimalID']==animal),
                         'CandidateRows':sum(a['AnimalID']==animal for a in audits),'ParseErrors':len(errors)})
        print(json.dumps(statuses[-1]),flush=True)
        if rows:pd.DataFrame(rows).to_csv(args.output/'trace_features_in_progress.csv',index=False)
    pd.DataFrame(audits).to_csv(args.output/'source_admission.csv',index=False)
    pd.DataFrame(equations).to_csv(args.output/'historical_processing_audit.csv',index=False)
    pd.DataFrame(inputs).to_csv(args.output/'input_sha256.csv',index=False)
    pd.DataFrame(statuses).to_csv(args.output/'animal_status.csv',index=False)
    if rows:
        d=validate_scope(pd.DataFrame(rows));d.to_csv(args.output/'trace_features.csv',index=False)
    (args.output/'STATUS.json').write_text(json.dumps({'Scope':'ZT3_ONLY','Animals':13,'Rows':len(rows),
       'SourceVerified':sum(a['SourceVerified'] for a in audits),'SourceCandidates':len(audits),
       'RawRecordingsModified':False,'HistoricalProcessingDoesNotValidatePhysicalCalibration':True},indent=2))
if __name__=='__main__':main()
