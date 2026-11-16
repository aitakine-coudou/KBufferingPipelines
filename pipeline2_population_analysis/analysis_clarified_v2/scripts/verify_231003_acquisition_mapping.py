#!/usr/bin/env python3
"""Bounded voltage-derived acquisition mapping check for Control 231003 only.

The nine-tap unity-DC kernel was identified from DH10Hz30 repeat 1 voltage,
then held fixed. No K target, tissue peak, Excel value, gain or offset is fitted.
Both literal printed zeroing and point-index precision recovery are reported.
"""
from pathlib import Path
import argparse,hashlib,json,re
import numpy as np
import pandas as pd
from reconstruct_applied_calibration import inspect_file,ROOT
from kbuffer_full.applied_calibration import Journal
from kbuffer_full.local_trace import PatchMasterFile
from kbuffer_full.protocols import parse_standard_wave_name


def export_filter(raw):
    sigma=np.sqrt(np.log(2))/(2*np.pi)*100/10
    lag=np.arange(-4,5);kernel=np.exp(-lag**2/(2*sigma*sigma));kernel/=kernel.sum()
    return np.convolve(np.pad(raw,(4,4),mode='edge'),kernel,mode='valid')


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--output',type=Path,required=True);args=ap.parse_args()
    args.output.mkdir(parents=True,exist_ok=False)
    folder=ROOT/'Kabeer_data/Control Experiment/ZT3/231003';path=folder/'231003_Experiment.pxp'
    waves,meta,h,errors=inspect_file(path);rows=[];inputs=[];zeroes=[];arrays={};hashes=[]
    for point_zero in [False,True]:
        j=Journal(h);j.observations={k.removeprefix('root:'):v for k,v in waves.items()}
        needed=set()
        for output in waves:
            if output.split(':')[-1].startswith('K_') and output.removeprefix('root:') in j.symbols:
                needed.update(j.ancestors(j.symbols[output.removeprefix('root:')]))
        for i in sorted(needed):
            n=j.nodes[i]
            if n.kind!='READ':continue
            name=n.meta.get('ImportName','');m=re.search(r'_(\d+)_(\d+)_(\d+)_(\d+)$',name);region=re.match('(DH|VH)',name)
            if not m or not region or int(m[4])!=2:continue
            f=folder/('slice2_DHC.dat' if region[1]=='DH' else 'slice1_VHC.dat');gi,count,sw,ch=map(int,m.groups())
            with PatchMasterFile(f) as p:
                ss=[s for s in p[gi-1] if int(s.hd['SeSeriesCount'])==count]
                if len(ss)!=1:raise ValueError('Nonunique recorded DAT series')
                tr=ss[0][sw-1][ch-1]
                if tr.value_unit()!='V' or tr.time_unit()!='s' or not np.isclose(tr.hd['TrXInterval'],.01):raise ValueError('Acquisition unit or sampling conflict')
                raw=tr.values();filtered=export_filter(raw).astype(np.float32)
                j.seed(i,filtered,'READ_DAT_UNITY_GAIN_INFER_G9_EXPORT:'+str(f)+':'+name)
                if not point_zero:inputs.append(dict(NodeID=i,ImportName=name,Path=str(f),Group=gi,SeriesCount=count,Sweep=sw,TraceOrdinal=ch,ADC=tr.hd['TrAdcChannel'],Units='V',SamplingHz=100,Samples=len(raw),Gain=1.,Filter='FIXED_G9_SIGMA_1.3250518176_EDGE_REPEAT',Role='TRAINING_VOLTAGE' if name=='DH_10Hz30_1_1_8_1_2' else 'HELD_OUT'))
        j.solve(point_zero=point_zero)
        mode='POINT_INDEX_ZERO' if point_zero else 'PRINTED_LITERAL_ZERO'
        for full,stored in waves.items():
            basename=full.split(':')[-1];node=j.symbols.get(full.removeprefix('root:'))
            if node is None or not (basename.startswith('K_') or basename.endswith('_K')):continue
            n=j.nodes[node];pred=n.value;mx=rms=np.nan;passed=False
            if pred is not None and pred.shape==stored.shape:
                e=pred-stored;mx=float(np.max(abs(e)));rms=float(np.sqrt(np.mean(e*e)));passed=bool(np.allclose(pred,stored,rtol=3e-6,atol=3e-6))
                arrays[mode+'__'+basename+'__prediction']=pred.astype(np.float32);arrays[mode+'__'+basename+'__stored']=stored
            k=parse_standard_wave_name(basename);primary=k is not None and k.protocol_id!='100Hz_1s'
            rows.append(dict(Mode=mode,Wave=full,Domain='STORED_K' if basename.startswith('K_') else 'VOLTAGE',RequiredForStoredK=node in needed,PrimaryProtocol=primary,RMSE=rms,MaxAbsoluteError=mx,WithinExistingTolerance=passed,Errors=json.dumps([dict(Line=j.nodes[a].line,Error=j.nodes[a].error) for a in j.ancestors(node) if j.nodes[a].error])))
        zeroes.extend(dict(Mode=mode,Line=n.line,Wave=n.name,**n.meta) for n in j.nodes if 'BackgroundPoint' in n.meta)
    for f in [path,folder/'slice2_DHC.dat',folder/'slice1_VHC.dat']:
        hashes.append(dict(Path=str(f),SHA256=hashlib.sha256(f.read_bytes()).hexdigest()))
    pd.DataFrame(rows).to_csv(args.output/'acquisition_to_PXP_to_K_validation.csv',index=False)
    pd.DataFrame(inputs).to_csv(args.output/'matched_DAT_sources.csv',index=False)
    pd.DataFrame(zeroes).to_csv(args.output/'zeroing_precision_validation.csv',index=False)
    pd.DataFrame(hashes).to_csv(args.output/'input_sha256.csv',index=False)
    np.savez_compressed(args.output/'waveform_checks.npz',**arrays)
    (args.output/'mapping_definition.json').write_text(json.dumps(dict(IdentifiedOn='DH10Hz30 repeat1 voltage only',Gain=1.,SigmaSamples=float(np.sqrt(np.log(2))/(2*np.pi)*100/10),Lags=list(range(-4,5)),Endpoint='REPEAT',InputUnits='V',OutputUnits='V',PointZero='Value read at history-specified sample; requires agreement with printed rounding interval',NoCalibrationParametersFit=True,PhysicalCalibrationAdmitted=False),indent=2))
    d=pd.DataFrame(rows);print(d[d.RequiredForStoredK].groupby(['Mode','Domain']).agg(N=('Wave','size'),Reproduced=('WithinExistingTolerance','sum'),MaxError=('MaxAbsoluteError','max')).to_string())


if __name__=='__main__':main()
