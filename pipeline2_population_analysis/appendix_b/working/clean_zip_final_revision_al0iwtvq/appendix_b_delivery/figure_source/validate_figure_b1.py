#!/usr/bin/env python3
"""Independent numeric/interface check of Figure B.1 inputs against accepted tables.

python figure_source/validate_figure_b1.py --accepted-run PATH
Without --accepted-run, verifies the packaged copy and saved coordinate checks.
Does not extract metrics, change curves or refit statistics.
"""
from pathlib import Path
import argparse,csv,hashlib,json
import numpy as np
HERE=Path(__file__).resolve().parent
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(path):
    with Path(path).open() as f:return list(csv.DictReader(f))
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--accepted-run',type=Path)
    args=ap.parse_args();m=json.loads((HERE/'processed_inputs_manifest.json').read_text())
    for name,digest in m['PackagedInputsSHA256'].items():assert sha(HERE/name)==digest,name
    z=np.load(HERE/'processed_curves.npz',allow_pickle=False)
    panels=read(HERE/'panel_actual_n.csv');groups=read(HERE/'group_centers.csv')
    animals=[k for k in z.files if k.startswith('HistoricalAppliedK__') and not k.endswith('__time')]
    assert len(animals)==86 and len(panels)==12 and len(groups)==19212
    assert not any(k.endswith('_250401') or k.endswith('_240515') for k in animals)
    all_points=0;checks=[]
    for p in panels:
        prefix=f"HistoricalAppliedK__{p['Condition']}__ZT{p['ZT']}__{p['Region']}__"
        selected=sorted(k for k in animals if k.startswith(prefix));ids=[k[len(prefix):] for k in selected]
        assert sorted(ids)==sorted(p['AnimalIDs'].split(';'))
        assert len(selected)==int(p['NWaveformAnimals'])
        rows=[r for r in groups if all(r[c]==p[c] for c in ['Condition','ZT','Region'])]
        y=np.array([float(r['MeanProcessedResponse']) for r in rows]);t=np.array([float(r['TimeFromOnset_s']) for r in rows])
        g=f"GROUP__{p['Condition']}__ZT{p['ZT']}__{p['Region']}"
        np.testing.assert_array_equal(z[g],y);np.testing.assert_array_equal(z[g+'__time'],t)
        assert np.isfinite(y).all() and len(y)==1601 and t[0]==-10 and t[-1]==150
        assert {int(r['NAnimals']) for r in rows}=={len(selected)}
        for key in selected:
            np.testing.assert_array_equal(z[key+'__time'],t);assert np.isfinite(z[key]).all()
            all_points+=len(z[key])
        # Validation only: verify supplied mean is consistent with its listed animals.
        # The plotted mean is copied above and is never replaced by this calculation.
        error=float(np.max(np.abs(np.mean(np.stack([z[k] for k in selected]),axis=0)-y)))
        assert error<1e-12,(g,error)
        checks.append({'Condition':p['Condition'],'ZT':int(p['ZT']),'Region':p['Region'],
                       'NAnimals':len(selected),'AnimalIDs':ids,'AcceptedMeanExactCopy':True,
                       'AcceptedMeanArithmeticConsistencyMaxAbsError':error})
    original_checks=False;original_points=0
    if args.accepted_run:
        src=args.accepted_run;delivery=json.loads((src/'DELIVERY_SHA256.json').read_text())
        for name,digest in m['UsedOriginalFilesSHA256'].items():
            assert sha(src/name)==digest==delivery[name],name
        zz=np.load(src/'waveform_figures/WAVEFORM_ANIMAL_CURVES.npz',allow_pickle=False)
        sourcekeys=[k for k in zz.files if k.startswith('HistoricalAppliedK__')]
        assert set(sourcekeys)=={k for k in z.files if k.startswith('HistoricalAppliedK__')}
        for key in sourcekeys:np.testing.assert_array_equal(z[key],zz[key]);original_points+=len(z[key])
        assert groups==[r for r in read(src/'waveform_figures/WAVEFORM_GROUP_CENTERS.csv') if r['Domain']=='HistoricalAppliedK']
        assert panels==[r for r in read(src/'waveform_figures/WAVEFORM_PANEL_ACTUAL_N.csv') if r['Domain']=='HistoricalAppliedK']
        original_checks=True
    plotted=json.loads((HERE/'PLOTTED_COORDINATE_CHECKS.json').read_text())
    assert plotted['AnimalCurves']==86 and plotted['AcceptedMeanCurves']==12
    assert plotted['AllLineCoordinatesExactlyEqualPackagedInputs']
    result={'Status':'PASS','AcceptedOriginalInputsIndependentlyCompared':original_checks,
            'AnimalRegionCurves':86,'AcceptedGroupMeanCurves':12,'AnimalResponseCoordinatesCompared':all_points,
            'AcceptedMeanResponseCoordinatesCompared':len(groups),'AnimalResponseAndTimeCoordinatesComparedToOriginalNPZ':original_points,
            'AllAnimalCurvesExactCopy':True,'AllAcceptedGroupMeansExactCopy':True,'AllPanelAnimalIDsAndNMatch':True,
            'PointwiseMeanConsistencyMaxAbsError':max(r['AcceptedMeanArithmeticConsistencyMaxAbsError'] for r in checks),
            'PhysicalMMAdmission':False,'AdditionalFilterOrFeatureEstimation':False,
            'FigurePDFSHA256':sha(HERE.parent/'figures/figure_b1.pdf'),
            'FigurePNGSHA256':sha(HERE.parent/'figures/figure_b1.png'),'Panels':checks}
    (HERE/'FIGURE_B1_NUMERICAL_VALIDATION.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k!='Panels'},indent=2))
if __name__=='__main__':main()
