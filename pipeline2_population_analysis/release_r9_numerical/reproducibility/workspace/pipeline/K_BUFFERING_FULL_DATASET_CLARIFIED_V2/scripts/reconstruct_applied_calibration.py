#!/usr/bin/env python3
"""Recover recorded PXP processing states in the authorized ZT3 scope.

No statistics or primary concentration admission is performed. Per-wave errors
and unsupported operations remain visible; the appendix is not an input to the
transformation. Acquisition recovery uses history import identities and fixed
voltage scaling, never tissue K peaks or Excel targets.
"""
from pathlib import Path
import argparse, json, re, sys, hashlib
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[3]
BASE=ROOT/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE'
sys.path.insert(0,str(BASE/'src'))
from kbuffer_full.applied_calibration import Journal, evaluate
from kbuffer_full.igor_pxp_reader import iter_pxp
from kbuffer_full.protocols import parse_standard_wave_name
from kbuffer_full.ingress import validate_manifest
from kbuffer_full.pipeline import _authoritative_pxp
from kbuffer_full.local_trace import PatchMasterFile


def inspect_file(path):
    waves={};metadata={};histories=[];errors=[]
    for rec in iter_pxp(path):
        if rec['type']=='wave':
            w=rec['wave'];value=np.asarray(w.data)
            if value.ndim==1 and np.issubdtype(value.dtype,np.number) and value.size:
                waves[w.full_path]=value
                metadata[w.full_path]=dict(Units=w.data_units,AxisUnits=w.axis_units[0],
                    SamplingHz=1/w.axis_delta[0] if w.axis_delta[0]>0 else None,
                    Note=w.notes.decode(errors='replace'),Formula=w.formula.decode(errors='replace'))
        elif rec['type']=='history':histories.append(rec['data'].decode('utf-8',errors='replace'))
        elif rec['type']=='wave_error':errors.append({k:v for k,v in rec.items() if k!='data'})
    return waves,metadata,'\n'.join(histories),errors


def dat_recovery(journal,folder,logs):
    """Only recover missing import states, using their recorded export tuple."""
    for i,node in enumerate(journal.nodes):
        if node.kind!='READ' or node.value is not None:continue
        imported=node.meta.get('ImportName','');m=re.search(r'_(\d+)_(\d+)_(\d+)_(\d+)$',imported)
        region=re.match(r'(DH|VH)',imported,re.I)
        if not m or not region or int(m[4])!=2:continue
        files=sorted(folder.glob('*'+('DHC' if region[1].upper()=='DH' else 'VHC')+'*.dat'))
        if len(files)!=1:
            logs.append(dict(NodeID=i,Status='DAT_SOURCE_NOT_UNIQUE',ImportName=imported));continue
        path=files[0]
        try:
            gi,count,sw,ch=map(int,m.groups())
            with PatchMasterFile(path) as patch:
                groups=patch[gi-1]
                candidates=[s for s in groups if int(s.hd['SeSeriesCount'])==count]
                if len(candidates)!=1:raise ValueError('Recorded series count is not unique')
                trace=candidates[0][sw-1][ch-1]
                if trace.value_unit()!='V' or trace.time_unit()!='s':raise ValueError('DAT units conflict')
                raw=trace.values()
                # The import tuple fixes the source. Unknown export smoothing
                # is not fabricated here; this is a raw candidate, clearly marked.
                origin=f'INFER_DAT_IMPORT_CANDIDATE:{path}:group{gi}:series{count}:sweep{sw}:trace{ch}:ADC{trace.hd["TrAdcChannel"]}'
                journal.seed(i,raw,origin)
                logs.append(dict(NodeID=i,Status='RAW_DAT_CANDIDATE_EXPORT_FILTER_UNCONFIRMED',
                    Path=str(path),SHA256=hashlib.sha256(path.read_bytes()).hexdigest(),ImportName=imported,
                    ADC=trace.hd['TrAdcChannel'],Units='V',Samples=len(raw),Gain=1.))
        except (ValueError,IndexError,KeyError,OSError) as exc:
            logs.append(dict(NodeID=i,Status='DAT_RECOVERY_UNRESOLVED',ImportName=imported,Error=str(exc)))


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--animals',nargs='+',required=True)
    ap.add_argument('--inferred-smooth100-box7x10',action='store_true',help='Explicit independently cross-checked effective post-calibration smoothing candidate')
    ap.add_argument('--output',type=Path,required=True);args=ap.parse_args()
    args.output.mkdir(parents=True,exist_ok=False)
    manifest=validate_manifest(pd.read_csv(ROOT/'pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/config/Cohort_Final.csv',dtype={'DateCode':str}))
    scope=manifest[manifest.Include & manifest.ZT.eq(3)]
    if not set(args.animals)<=set(scope.AnimalID):raise ValueError('Only included ZT3 animals are authorized')
    scope=scope[scope.AnimalID.isin(args.animals)]
    rows=[];details=[];inputhash=[];allrecoveries=[];overview=[];assignments=[]
    for row in scope.to_dict('records'):
        animal=row['AnimalID'];path,reason,_=_authoritative_pxp(ROOT/'Kabeer_data',row)
        folder=args.output/animal;folder.mkdir()
        waves,meta,history,errors=inspect_file(path)
        (folder/'history.txt').write_text(history)
        (folder/'parse_warnings.json').write_text(json.dumps(errors,indent=2,default=str))
        journal=Journal(history)
        if args.inferred_smooth100_box7x10:journal.use_inferred_smooth100_box7x10()
        journal.anchor(waves);journal.solve()
        recovery=[];dat_recovery(journal,path.parent,recovery);journal.solve()
        final_ancestry=set()
        for output in waves:
            name=output.removeprefix('root:')
            if output.split(':')[-1].startswith('K_') and name in journal.symbols:
                final_ancestry.update(journal.ancestors(journal.symbols[name]))
        for i,n in enumerate(journal.nodes):
            if n.meta.get('SensorCalibration'):
                assignments.append(dict(AnimalID=animal,NodeID=i,HistoryLine=n.line,Command=n.command,
                    InputNodeIDs=json.dumps(n.parents),InputNames=json.dumps(n.meta['InputNames']),
                    InputSources=json.dumps([sorted(journal.nodes[p].origins) for p in n.parents]),
                    InputStatesAvailable=all(journal.nodes[p].value is not None for p in n.parents),
                    ContributesToFinalStoredWave=i in final_ancestry,
                    State='RECONSTRUCTED_RECORDED_ASSIGNMENT' if n.value is not None else 'INPUT_STATE_UNRESOLVED',
                    ComparisonScope='FINAL_STORED_DESCENDANTS; NO_EARLIER_OUTPUT_SNAPSHOT_CLAIM'))
        pd.DataFrame(journal.events).to_csv(folder/'history_events.csv',index=False)
        pd.DataFrame(journal.decay_fits).to_csv(folder/'excluded_curve_fit_assignments.csv',index=False)
        pd.DataFrame(recovery).to_csv(folder/'missing_state_recovery.csv',index=False)
        allrecoveries.extend(dict(AnimalID=animal,**r) for r in recovery)
        inputhash.append(dict(AnimalID=animal,Role='AUTHORITATIVE_PXP',Path=str(path),
                              SHA256=hashlib.sha256(path.read_bytes()).hexdigest(),Selection=reason))
        arrays={};start=len(rows)
        for output,stored in waves.items():
            basename=output.split(':')[-1]
            if not basename.startswith('K_'):continue
            result=journal.reconstruct(output);cals=result['CalibrationEvents'];finalcal=cals[-1] if cals else None
            key=parse_standard_wave_name(basename)
            primary=key is not None and key.protocol_id!='100Hz_1s' and key.region in str(row.get('FilenameRegions','DH;VH')).split(';')
            identity_conflicts=[]
            if primary and finalcal:
                for name in finalcal['InputNames']:
                    sourcekey=parse_standard_wave_name(name.split(':')[-1])
                    if sourcekey is None or (sourcekey.region,sourcekey.protocol_id,sourcekey.repeat)!=(key.region,key.protocol_id,key.repeat):
                        identity_conflicts.append(name)
            prediction=result['Values'];errmax=rmse=np.nan;passed=False
            if prediction is not None and prediction.shape==stored.shape:
                error=prediction-stored;errmax=float(np.max(np.abs(error)));rmse=float(np.sqrt(np.mean(error*error)))
                passed=bool(np.allclose(prediction,stored,rtol=3e-6,atol=3e-6))
                arrays[basename+'_reconstructed']=prediction.astype(np.float32)
                arrays[basename+'_stored']=stored
            ancestors=result.get('AncestorNodes',[])
            ops=[dict(NodeID=i,Line=journal.nodes[i].line,Kind=journal.nodes[i].kind,
                      Command=journal.nodes[i].command,Metadata=journal.nodes[i].meta)
                 for i in ancestors if journal.nodes[i].kind not in {'READ'}]
            post=[o for o in ops if finalcal is not None and o['NodeID']>finalcal['NodeID']]
            uncertain_binom=any(o['Metadata'].get('RuntimeVariantUnresolved') for o in ops)
            inputnodes=journal.nodes[finalcal['NodeID']].parents if finalcal else []
            importnodes=sorted({i for j in inputnodes for i in journal.ancestors(j) if journal.nodes[i].kind=='READ'})
            imports=[dict(NodeID=i,**journal.nodes[i].meta) for i in importnodes]
            channels=[]
            for info in imports:
                m=re.search(r'_(\d+)_(\d+)_(\d+)_(\d+)$',info.get('ImportName',''))
                channels.append('IGOR_EXPORT_TRACE_'+m[4] if m else 'UNRESOLVED_IMPORT_CHANNEL')
            sources=sorted({s for j in inputnodes for s in journal.nodes[j].origins if s.startswith(('READ_FINAL_PXP:','INFER_DAT_IMPORT_CANDIDATE:'))})
            origins=sorted({s for j in inputnodes for s in journal.nodes[j].origins})
            inverse=any('INFER_INVERSE' in s for s in origins)
            pre=[o for o in ops if finalcal is not None and o['NodeID']<finalcal['NodeID']]
            coordinate='; '.join('L'+str(o['Line'])+':'+o['Command'] for o in pre) or 'NO_PRECALIBRATION_ARITHMETIC_RECORDED'
            if inverse:coordinate+='; PRIOR_STATE_RECOVERED_BY_INVERTING_RECORDED_LATER_AFFINE_EDITS'
            if any('INFER_UNRECORDED_FOLDER_RELOCATION' in s for s in origins):coordinate+='; UNIQUE_PRESERVED_LEAF_IDENTITY_FOLDER_RELOCATION_INFERRED'
            directmax=np.nan
            if finalcal:
                try:
                    current=[waves['root:'+name] if 'root:'+name in waves else waves[name] for name in finalcal['InputNames']]
                    direct=evaluate(finalcal['NormalizedExpression'],{'v'+str(i):v for i,v in enumerate(current)})
                    if direct.shape==stored.shape:directmax=float(np.max(np.abs(direct-stored)))
                except (KeyError,ValueError,FloatingPointError,SyntaxError):pass
            if not finalcal:
                status='FINAL_OUTPUT_HAS_NO_SENSOR_ASSIGNMENT'
                explanation='Final recorded lineage contains a copy or edit without a sensor-calibration assignment; no equation invented'
            elif prediction is None:
                status='INPUT_STATE_UNRESOLVED';explanation='Required historical input version is absent or blocked by a noninvertible/unsupported edit'
            elif prediction.shape!=stored.shape:
                status='SOURCE_LENGTH_MISMATCH';explanation='Recorded source state and final output lengths differ; no resampling invented'
            elif passed:
                status='REPRODUCED_RECORDED_PROCESSING';explanation='Full stored waveform reproduced from independently observed voltage and recorded operations'
            elif uncertain_binom:
                status='MISMATCH_BINOMIAL_RUNTIME_VARIANT_UNRESOLVED'
                explanation='Recorded default Smooth num>=50 has an Igor runtime-dependent multipass-box variant; original-binomial candidate is not an exact match'
            elif any(s.startswith('INFER_DAT_IMPORT_CANDIDATE:') for s in sources):
                status='MISMATCH_DAT_EXPORT_PROCESSING_UNRESOLVED'
                explanation='History-matched raw DAT candidate does not recreate the missing exported PXP input state; export filtering/reference remains unconfirmed'
            else:
                status='MISMATCH_RECORDED_STATE_OR_UNLOGGED_EDIT'
                explanation='Recorded equation and supported operation order do not fully reproduce final snapshot; inspect detailed lineage and preserved versions'
            compact=dict(AnimalID=animal,OutputWave=output,PrimaryProtocol=primary,
                InputSource=';'.join(sources),Channel=';'.join(sorted(set(channels))),
                HistoryEvent=('L'+str(finalcal['Line'])+': '+finalcal['Command']) if finalcal else 'NO_SENSOR_ASSIGNMENT_IN_FINAL_LINEAGE',
                InputCoordinateTransformation=coordinate,
                CalibrationExpression=finalcal['Expression'] if finalcal else '',
                PostCalibrationOperations='; '.join('L'+str(o['Line'])+':'+o['Command'] for o in post) or 'NONE_RECORDED',
                ReconstructionStatus=status,RMSE=rmse,MaxAbsoluteError=errmax,
                SourceIdentityMatchesOutput=not identity_conflicts if primary else None,
                SourceIdentityConflicts=';'.join(identity_conflicts),
                PrimaryMeasurementAdmitted=False,
                FinalInputOnlyMaxAbsoluteError=directmax,
                EvidenceState='READ_HISTORY_AND_ARRAYS;INFER_REPLAY_STATE',
                RemainingUncertainty=('SMOOTH100_EFFECTIVE_7POINT_10PASS_MAPPING_INFERRED_RUNTIME_INTERNALS_UNCONFIRMED;' if uncertain_binom and args.inferred_smooth100_box7x10 else 'BINOMIAL_RUNTIME_VARIANT;' if uncertain_binom else '')+'PHYSICAL_SENSOR_TRANSFER_NOT_CERTIFIED',
                MismatchExplanation=explanation)
            rows.append(compact)
            details.append(dict(AnimalID=animal,OutputWave=output,OutputMetadata=meta[output],
                PrimaryProtocol=primary,CalibrationEvents=cals,RelevantOperations=ops,InputImports=imports,
                InputNodeIDs=inputnodes,Origins=origins,Errors=result.get('Errors',[]),PhysicalCalibrationAdmitted=False))
        np.savez_compressed(folder/'waveform_reconstructions.npz',**arrays)
        q=pd.DataFrame(rows[start:]);overview.append(dict(AnimalID=animal,StoredKWaves=len(q),
            PrimaryKWaves=int(q.PrimaryProtocol.sum()),Reproduced=int(q.ReconstructionStatus.eq('REPRODUCED_RECORDED_PROCESSING').sum()),
            PrimaryReproduced=int((q.PrimaryProtocol & q.ReconstructionStatus.eq('REPRODUCED_RECORDED_PROCESSING')).sum()),
            CurveFitAssignmentsExcluded=len(journal.decay_fits),GraphVersions=len(journal.nodes)))
        print(json.dumps(overview[-1]),flush=True)
    pd.DataFrame(rows).to_csv(args.output/'per_wave_reconstruction.csv',index=False)
    (args.output/'per_wave_detailed_lineage.json').write_text(json.dumps(details,indent=2))
    pd.DataFrame(overview).to_csv(args.output/'animal_summary.csv',index=False)
    pd.DataFrame(inputhash).to_csv(args.output/'input_sha256.csv',index=False)
    pd.DataFrame(allrecoveries).to_csv(args.output/'DAT_recovery_audit.csv',index=False)
    pd.DataFrame(assignments).to_csv(args.output/'all_sensor_calibration_assignments.csv',index=False)
    print(json.dumps({'Animals':len(scope),'StoredOutputs':len(rows),'PhysicalCalibrationAdmitted':False,'NoStatisticsRun':True},indent=2))


if __name__=='__main__':main()
