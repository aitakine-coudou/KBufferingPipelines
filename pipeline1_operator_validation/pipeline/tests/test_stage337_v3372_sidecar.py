from pathlib import Path
import numpy as np
import pandas as pd

from stage337_v3372_sidecar import _plot_source_trace_qc, model_gee_contrast_public


def test_model_gee_public_design_statsmodels_compatible():
    currents=[50,75,100,125,150,175]
    rows=[];base=[]
    for r,base_slope,drug_shift in [('DH',2.0,1.0),('VH',1.5,0.0)]:
        for s in range(4):
            sid=f'{r}{s}'
            for j,cur in enumerate(currents,1):
                base.append({'sid':sid,'r':r,'current':cur,'peak_depolarization_mV':5+base_slope*j,'q':'CONTROL'})
                rows.append({'sid':sid,'r':r,'current':cur,'peak_depolarization_mV':5+(base_slope+drug_shift)*j,'q':'MFA'})
    v,info=model_gee_contrast_public(pd.DataFrame(rows),pd.DataFrame(base),'peak_depolarization_mV')
    assert np.allclose(v,[1.0,0.0,1.0],atol=1e-7)
    assert info['n_sources']==8


def test_trace_overlay_creates_requested_six_current_view(tmp_path: Path):
    t=np.linspace(-2,8,51);rows=[]
    for q,offset in [('CONTROL',0.0),('MFA',0.7)]:
        for cur in [50,75,100,125,150,175]:
            y=(cur/50.0)*(1/(1+np.exp(-(t-0.5))))+offset*(1/(1+np.exp(-(t-0.5))))
            for tt,v in zip(t,y):
                rows.append({'sid':'S1','r':'DH','q':q,'current':cur,'relative_t_s':tt,'depolarization_mV':v})
    rec=_plot_source_trace_qc(pd.DataFrame(rows),pd.DataFrame(),'S1','MFA',tmp_path)
    types={x['figure_type'] for x in rec}
    assert {'paired_current_panels','six_current_overlay','control_to_perturbation_overlay'}<=types
    assert all(Path(x['path']).is_file() and Path(x['path']).stat().st_size>1000 for x in rec)
