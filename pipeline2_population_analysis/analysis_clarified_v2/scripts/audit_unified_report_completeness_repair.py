#!/usr/bin/env python3
"""Independent final-figure, frozen-value and processed-weighting audit.

Reads final report ledgers, frozen numerical tables and already exported
processed vectors only. It never opens acquisition recordings or reruns a
feature, calibration, bootstrap, permutation or reference model.
"""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

EXCLUDED={'Control_ZT3_250401','Epileptic_ZT8_240515'}
ALLOWED={'CACHE_OR_EXPORT_MISSING','NOT_SELECTED_FOR_THIS_FIGURE','SOURCE_STATE_UNRESOLVED','METRIC_QC_FAILED',
         'UNDERSHOOT_NOT_DETECTED','REFERENCE_LOAD_OUT_OF_SUPPORT','INSUFFICIENT_VALID_PROTOCOLS','INSUFFICIENT_REFERENCE_UNCERTAINTY'}
ID=['Domain','Condition','ZT','AnimalID','Region','ProtocolID','Metric']
TRIAL=['Domain','Condition','ZT','AnimalID','Region','ProtocolID','Repeat']


def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def flag(value):
    if isinstance(value,(bool,np.bool_)):return bool(value)
    if isinstance(value,str) and value in ('True','False'):return value=='True'
    if isinstance(value,(int,float,np.integer,np.floating)) and np.isfinite(value) and value in (0,1):return bool(value)
    raise AssertionError(f'Missing or noncanonical required report Boolean: {value!r}')


def scalar_contract(frame):
    d=frame.copy()
    for col in ['ExpectedInFigure','MeasurementEligible','Plotted','ProcessedWaveformOrExportExists','ValueAvailable']:
        d[col]=d[col].map(flag)
    finite=np.isfinite(pd.to_numeric(d.Value,errors='coerce'))
    assert (finite==d.ValueAvailable).all(),'ValueAvailable does not describe the actual scalar value'
    assert not (d.Plotted&~finite).any(),'Nonfinite scalar is marked plotted'
    assert not (d.ExpectedInFigure&d.MeasurementEligible&finite&~d.Plotted).any(),'Supported expected finite scalar omitted'
    assert not (d.Plotted&~d.ExpectedInFigure).any(),'Out-of-scope scalar plotted'
    missing=d.ExpectedInFigure&~d.Plotted
    assert d.loc[missing,'OmissionCategory'].isin(ALLOWED).all(),'Unclassified expected omission'
    assert d.loc[missing,'ExactReason'].notna().all(),'Expected omission lacks exact reason'
    qc=missing&~d.MeasurementEligible
    assert not d.loc[qc,'OmissionCategory'].eq('CACHE_OR_EXPORT_MISSING').any(),'Metric/source failure conflated with cache absence'
    # A finite supported point remains admissible when its uncertainty is
    # unavailable. CI absence must never silently remove the point.
    if 'CIPlotted' in d:
        shown=d.CIPlotted.dropna().map(flag)
        assert not (shown & ~(np.isfinite(d.loc[shown.index,'CI95Low'])&np.isfinite(d.loc[shown.index,'CI95High']))).any()
    return {'Rows':len(d),'Expected':int(d.ExpectedInFigure.sum()),'Plotted':int(d.Plotted.sum()),
            'FinitePointsWithoutCI':int((d.Plotted&(~np.isfinite(d.CI95Low)|~np.isfinite(d.CI95High))).sum())}


def assert_equal_animal_center(curves,center):
    expected=np.mean(np.vstack(list(curves.values())),axis=0)
    assert np.allclose(expected,center,rtol=5e-12,atol=5e-12),'Group curve is not equally weighted across animals'
    return float(np.max(np.abs(expected-center)))


def check_main_domain(index):
    main=index[index.Placement.eq('MAIN')]
    assert main.Domain.eq('HistoricalAppliedK').all(),'Voltage or mixed domain appears in main scientific figures'
    assert main.FigureID.astype(str).str.contains('processed_tableau').any(),'Main processed K tableau absent'


def frozen_scalar_checks(d,r9,r9a):
    paths=[r9/'05_corrected_database/animal_protocol_metrics.csv',r9/'05_corrected_database/challenge_metric_long.csv',
           r9a/'equal100/challenge_metric_long.csv',r9a/'train_extension/animal_train_extension.csv',
           r9a/'mixed_minus_equal100_animal_metrics.csv']
    count=0;maximum=0.
    for path in paths:
        source=pd.read_csv(path,low_memory=False)
        q=d[d.InputTable.eq(str(path.resolve()))&~d.AnimalID.fillna('').str.startswith('__')]
        if q.empty:continue
        lookup={tuple(r[k] for k in ID):r for r in source.to_dict('records')}
        for row in q.to_dict('records'):
            key=tuple(row[k] for k in ID);assert key in lookup,('Report identity not in frozen source',key)
            expected=lookup[key]
            assert flag(row['MeasurementEligible'])==flag(expected['Eligible'])
            assert np.isclose(row['Value'],expected['Value'],rtol=3e-12,atol=3e-12,equal_nan=True)
            if np.isfinite(row['Value']):maximum=max(maximum,abs(row['Value']-expected['Value']))
            count+=1
    original=pd.read_csv(paths[0]);core=d[d.FigureID.str.startswith('core_sustained_metrics_')&d.ExpectedInFigure.map(flag)&~d.AnimalID.fillna('').str.startswith('__')]
    expected=original[original.ProtocolID.eq('10Hz_30s')]
    assert len(core)==len(expected)==4048,'Sustained23metric expected slots are not complete in both domains'
    assert core[core.Domain.eq('HistoricalAppliedK')].Metric.nunique()==23
    assert set(map(tuple,core[ID].to_numpy()))==set(map(tuple,expected[ID].to_numpy()))
    overlays=d[d.AnalysisUnit.fillna('').eq('GROUP_SUMMARY_OVERLAY')]
    for domain in ['HistoricalAppliedK','VoltagePXP']:
        for prefix,expected_n in [('core_sustained_metrics_',276),('frozen_mixed_protocol_challenge_secondary',96)]:
            q=overlays[overlays.Domain.eq(domain)&overlays.FigureID.str.startswith(prefix)]
            assert len(q)==expected_n,('Group overlay coverage incomplete',domain,prefix,len(q))
    for path,g in overlays.groupby('InputTable'):
        if not isinstance(path,str) or not path.endswith('group_summaries.csv'):continue
        source=pd.read_csv(path)
        for row in g.to_dict('records'):
            mask=np.ones(len(source),bool)
            for k in ['Domain','Condition','ZT','Region','ProtocolID','Metric']:mask&=source[k].eq(row[k])
            q=source[mask];assert len(q)==1
            e=q.iloc[0]
            for actual,col in [('Value','Center'),('CI95Low','CenterCI95Low'),('CI95High','CenterCI95High')]:
                assert np.isclose(row[actual],e[col],rtol=3e-12,atol=3e-12,equal_nan=True)
            if 'NAnimals' in row and pd.notna(row['NAnimals']):assert row['NAnimals']==e.NAnimals
    return {'FrozenAnimalValueChecks':count,'MaxDiscrepancy':maximum,'ExpectedCoreSlots':len(core),'GroupOverlayRows':len(overlays)}


def waveform_checks(waveforms,tableau,r9):
    m=pd.read_csv(waveforms/'PROCESSED_WAVEFORM_TRIAL_MANIFEST.csv',low_memory=False)
    gates=pd.read_csv(r9/'05_corrected_database/per_trial_metric_eligibility.csv',low_memory=False)
    gates=gates[gates.ProtocolID.eq('10Hz_30s')&gates.Metric.eq('PeakAmplitude')]
    both=m.merge(gates[TRIAL+['Eligible']],on=TRIAL,validate='one_to_one')
    assert len(both)==352 and (both.MeasurementEligible.map(flag)==both.Eligible.map(flag)).all()
    used=both[both.PlotDataReady.map(flag)&both.MeasurementEligible.map(flag)]
    data={};source_hash_checks=0
    for row in used.to_dict('records'):
        path=Path(row['ExportNPZ']);assert path.is_file()
        if 'ExportNPZSHA256' in row:assert sha(path)==row['ExportNPZSHA256']
        with np.load(path,allow_pickle=False) as z:
            t=np.asarray(z['time_from_stimulus_onset'],float);y=np.asarray(z['processed_response'],float)
        assert t.shape==y.shape and t.ndim==1 and np.isfinite(t).all() and np.isfinite(y).all() and (np.diff(t)>0).all()
        if 'ProcessedResponseSHA256' in row:
            assert hashlib.sha256(np.ascontiguousarray(y,dtype=float).tobytes()).hexdigest()==row['ProcessedResponseSHA256']
        key=tuple(row[k] for k in ['Domain','Condition','ZT','Region'])
        data.setdefault(key,{}).setdefault(row['AnimalID'],[]).append((t,y));source_hash_checks+=1
    panel=pd.read_csv(tableau/'WAVEFORM_PANEL_ACTUAL_N.csv');centers=pd.read_csv(tableau/'WAVEFORM_GROUP_CENTERS.csv')
    maximum=0.;animals_checked=0
    with np.load(tableau/'WAVEFORM_ANIMAL_CURVES.npz',allow_pickle=False) as curves:
        for r in panel.to_dict('records'):
            key=tuple(r[k] for k in ['Domain','Condition','ZT','Region']);actual=data.get(key,{})
            assert r['NWaveformAnimals']==len(actual) and r['NWaveformTrials']==sum(map(len,actual.values()))
            actual_curves={}
            for animal,trials in actual.items():
                name=f"{r['Domain']}__{r['Condition']}__ZT{int(r['ZT'])}__{r['Region']}__{animal}"
                grid=curves[name+'__time'];saved=curves[name]
                for t,_ in trials:assert grid[0]>=t[0]-1e-10 and grid[-1]<=t[-1]+1e-10
                expected=np.mean(np.stack([np.interp(grid,t,y) for t,y in trials]),axis=0)
                assert np.allclose(saved,expected,rtol=5e-12,atol=5e-12),'Animal curve differs from its accepted technical-trial mean'
                actual_curves[animal]=saved;animals_checked+=1
            q=centers
            mask=np.ones(len(q),bool)
            for col,val in zip(['Domain','Condition','ZT','Region'],key):mask&=q[col].eq(val)
            q=q[mask].sort_values('TimeFromOnset_s')
            if actual:
                assert q.NAnimals.eq(len(actual)).all()
                maximum=max(maximum,assert_equal_animal_center(actual_curves,q.MeanProcessedResponse.to_numpy(float)))
            else:assert q.empty
    return {'ExpectedTrials':352,'FrozenEligibleTrials':int(both.Eligible.sum()),'DisplayedProcessedTrials':len(used),
            'ProcessedVectorHashChecks':source_hash_checks,'AnimalTechnicalMeansChecked':animals_checked,
            'PanelNChecks':len(panel),'MaxEqualAnimalGroupMeanDiscrepancy':maximum,
            'EligibleTrialsNotDisplayed':int((both.Eligible&~both.PlotDataReady).sum())}


def run(args):
    args.output.mkdir(parents=True,exist_ok=False)
    index_path=args.run/'report/FINAL_FIGURE_INDEX.csv';ledger_path=args.run/'report/FIGURE_TO_DATA_COMPLETENESS_LEDGER.csv'
    index=pd.read_csv(index_path);d=pd.read_csv(ledger_path,low_memory=False)
    assert not d.AnimalID.isin(EXCLUDED).any(),'Excluded animal appears in report'
    check_main_domain(index)
    assert not d.Units.fillna('').astype(str).str.contains(r'\bmM\b',regex=True).any(),'Historical or voltage result falsely labelled physical mM'
    if 'PhysicalAdmission' in d:assert not d.PhysicalAdmission.dropna().map(flag).any()
    scalar=d[d.ExportType.eq('FROZEN_SCALAR_OR_SCORE')].copy()
    contracts=scalar_contract(scalar)
    frozen=frozen_scalar_checks(scalar,args.r9,args.r9a)
    assets=[]
    for r in index.to_dict('records'):
        q=d[d.FigureID.eq(r['FigureID'])&d.Domain.eq(r['Domain'])]
        assert len(q) and q.ExpectedInFigure.map(flag).any(),('Final figure lacks expected-value coverage',r['FigureID'])
        for col in ['PNG','PDF']:
            path=Path(r[col]);assert path.is_file();assets.append({'FigureID':r['FigureID'],'Domain':r['Domain'],'Format':col,'Path':str(path.resolve()),'SHA256':sha(path)})
    hashes=[]
    for path,g in d.dropna(subset=['InputTable','InputSHA256']).groupby('InputTable'):
        if not str(path):continue
        assert g.InputSHA256.nunique()==1,('Contradictory source hashes',path)
        assert Path(path).is_file() and sha(path)==g.InputSHA256.iloc[0],('Input changed',path)
        hashes.append({'Path':path,'SHA256':g.InputSHA256.iloc[0]})
    wave=waveform_checks(args.waveforms,args.tableau,args.r9)
    summary={'Pass':True,'FinalFigurePairs':len(index),'MainHistoricalFigurePairs':int(index.Placement.eq('MAIN').sum()),
             'CompleteLedgerRows':len(d),'ScalarContract':contracts,'IndependentFrozenValues':frozen,'Waveforms':wave,
             'InputHashChecks':len(hashes),'FigureAssetHashChecks':len(assets),'ScientificAnalysisRerun':False,
             'RawRecordingsRead':False,'PhysicalCertification':False}
    (args.output/'qa_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    pd.DataFrame(assets).to_csv(args.output/'FINAL_FIGURE_HASH_CHECKS.csv',index=False)
    pd.DataFrame(hashes).to_csv(args.output/'LEDGER_INPUT_HASH_CHECKS.csv',index=False)
    print(json.dumps(summary,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ['run','r9','r9a','waveforms','tableau','output']:p.add_argument('--'+name,type=Path,required=True)
    run(p.parse_args())
