#!/usr/bin/env python3
"""Render frozen protocol-family results and enumerate every figure candidate.

No inference, admission, feature extraction or source transformation occurs here.
The unchanged R9a drawing functions retain their frozen group centers and CIs.
"""
from pathlib import Path
import argparse,hashlib,json,shutil
import numpy as np
import pandas as pd
import report_protocol_family_r9a as frozen

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def reason(row):
    text=str(row.get('MissingReason',''))
    low=text.lower()
    if any(x in low for x in ['replay','source','smooth','prefactor','scale','calibration','identity']):return 'SOURCE_STATE_UNRESOLVED',text
    if 'undershoot' in low and any(x in low for x in ['detect','positive','absent']):return 'UNDERSHOOT_NOT_DETECTED',text
    if any(x in low for x in ['protocol','point','equal100','component']):return 'INSUFFICIENT_VALID_PROTOCOLS',text
    return 'METRIC_QC_FAILED',text

def ledger(values,domain,figure,selected,table,source_paths,protocols=None):
    rows=[];input_hash=sha(table)
    for rec in values[values.Domain.eq(domain)].to_dict('records'):
        chosen=rec['Metric'] in selected and (protocols is None or rec['ProtocolID'] in protocols)
        eligible=rec['Eligible'];assert isinstance(eligible,(bool,np.bool_))
        plotted=chosen and eligible and np.isfinite(rec['Value'])
        if not chosen:cat,detail='NOT_SELECTED_FOR_THIS_FIGURE','Metric/protocol outside the declared panel scope'
        elif not plotted:cat,detail=reason(rec)
        else:cat,detail='',''
        sources=source_paths.get((domain,rec['AnimalID'],rec['Region']),[])
        rows.append(dict(FigureID=figure,PanelID=f"{rec['Metric']}__ZT{rec['ZT']}__{rec['Region']}",Domain=domain,
          Condition=rec['Condition'],ZT=rec['ZT'],AnimalID=rec['AnimalID'],Region=rec['Region'],ProtocolID=rec['ProtocolID'],
          Metric=rec['Metric'],Units=rec['Units'],SourceExists=any(Path(s).is_file() for s in sources),SourcePaths=';'.join(sources),
          MeasurementEligible=eligible,ProcessedWaveformOrExportExists=bool(np.isfinite(rec['Value'])),ScalarRecordExists=True,ExportType='FROZEN_SCALAR_OR_SCORE',
          Plotted=plotted,ExpectedInFigure=chosen,OmissionCategory=cat,ExactReason=detail,
          UncertaintyStatus='FROZEN_POINTWISE_ANIMAL_BOOTSTRAP_CI_NOT_MULTIPLICITY_ADJUSTED',
          InputTable=str(table.resolve()),InputSHA256=input_hash,Value=rec['Value'],NTrials=rec.get('NTrials',np.nan),
          RepeatIDsUsed=rec.get('RepeatIDsUsed',''),PhysicalAdmission=False))
    return rows

def main():
    p=argparse.ArgumentParser();p.add_argument('--r9',type=Path,required=True);p.add_argument('--r9a',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    a.output.mkdir(exist_ok=False,parents=True);data=a.output/'input_data';data.mkdir()
    db=a.r9/'05_corrected_database';tables={'animals':db/'animal_protocol_metrics.csv','r9groups':db/'protocol_inference/group_summaries.csv',
      'equal':a.r9a/'equal100/challenge_metric_long.csv','equalgroups':a.r9a/'equal100/population_inference/group_summaries.csv',
      'train':a.r9a/'train_extension/animal_train_extension.csv','traingroups':a.r9a/'train_extension/population_inference/group_summaries.csv',
      'delta':a.r9a/'mixed_minus_equal100_animal_metrics.csv','deltagroups':a.r9a/'mixed_minus_equal100/population_inference/group_summaries.csv'}
    dfs={name:frozen.read(path) for name,path in tables.items()}
    trace_path=db/'trial_features.csv';trace=frozen.read(trace_path);source_paths={}
    for key,g in trace.groupby(['Domain','AnimalID','Region']):
        source_paths[key]=sorted(set(str(v) for col in ['SourceFile','PXPFile'] if col in g for v in g[col].dropna() if str(v)))
    for name,path in tables.items():shutil.copyfile(path,data/(name+'.csv'))
    manifests=[];rows=[];figures=[]
    for domain in frozen.DOMAINS:
        dest=a.output/('main' if domain=='HistoricalAppliedK' else 'voltage');dest.mkdir()
        configurations=[('equal100_temporal_patterns',dfs['animals'],['EF_AccumulationOverClearance'],'animals',['2.5Hz_40s','5Hz_20s','10Hz_10s']),
          ('equal100_challenge',dfs['equal'],frozen.TRAITS,'equal',None),
          ('train_extension',dfs['train'],['TrainExtension__'+m for m in frozen.TRAIN],'train',None),
          ('mixed_equal100_difference',dfs['delta'],['MixedMinusEqual100__'+m for m in frozen.TRAITS],'delta',None)]
        frozen.equal_companion(dfs['animals'],dfs['r9groups'],domain,dest,manifests)
        frozen.panels(dfs['equal'],dfs['equalgroups'],frozen.TRAITS,frozen.TITLES,domain,'Equal100 observed-response challenge fits',dest,'equal100_challenge_'+domain,manifests,
          'Blue Control; red Pilocarpine (Epileptic in tables). Dots: animals; diamonds/bars: mean/pointwise95% animal CI; counts C/E.\nAll3 equal100 protocols required. Predictor: model-specific response amplitude or accumulation rate, not stimulation frequency. Slopes are associations.')
        frozen.panels(dfs['train'],dfs['traingroups'],['TrainExtension__'+m for m in frozen.TRAIN],frozen.TT,domain,'Paired10-Hz train extension:30s versus10s',dest,'train_extension_'+domain,manifests,
          'Blue Control; red Pilocarpine. Animal contrasts; counts C/E. Frozen pointwise95% animal CIs.\nlog(long/short) except EBF difference; duration and pulse count covary. No division by3 or technical pairing; total AUC windows differ.')
        frozen.panels(dfs['delta'],dfs['deltagroups'],['MixedMinusEqual100__'+m for m in frozen.TRAITS],frozen.TITLES,domain,'Secondary sensitivity: mixed minus equal100, matched animals',dest,'mixed_equal100_difference_'+domain,manifests,
          'Blue Control; red Pilocarpine. Same animals/common-trial aggregates; animal differences and mean/pointwise95% CI.\nMixed protocol response-amplitude association minus equal100; no missing point substituted. Counts C/E.')
        for name,values,metrics,key,protocols in configurations:
            fid=name+'_'+domain
            rows.extend(ledger(values,domain,fid,metrics,tables[key],source_paths,protocols))
            rec=[m for m in manifests if m['Figure']==fid and m['Format']=='pdf'][0]
            figures.append(dict(FigureID=fid,Domain=domain,Placement='SUPPLEMENT' if domain=='VoltagePXP' or name.startswith('mixed_') else 'MAIN',
              PDF=rec['Path'],PNG=str(dest/(fid+'.png')),Caption=rec['Caption'],InputTable=str(tables[key].resolve())))
    pd.DataFrame(rows).to_csv(a.output/'FIGURE_DATA_LEDGER.csv',index=False)
    pd.DataFrame(figures).to_csv(a.output/'FIGURE_MANIFEST.csv',index=False)
    pd.DataFrame([dict(Name=k,Path=str(v.resolve()),SHA256=sha(v)) for k,v in (tables|{'source_metadata':trace_path}).items()]).to_csv(a.output/'INPUT_SHA256.csv',index=False)
    result=dict(FigureCount=len(figures),LedgerRows=len(rows),Plotted=int(sum(r['Plotted'] for r in rows)),NewInference=False,FrozenSourceModified=False)
    (a.output/'STATUS.json').write_text(json.dumps(result,indent=2));print(json.dumps(result))
if __name__=='__main__':main()
