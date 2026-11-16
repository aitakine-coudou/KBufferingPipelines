"""Read-only access to the exact model and four retained intrinsic configurations.
The exploratory ODE conditions are set by `params`; this does not modify inputs.
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
R=Path(__file__).resolve().parents[1]
I=R/'input/Article1_Sustained_Load'
sys.path.insert(0,str(I/'reference_code'))
from astrodeg.model import row_params,ModelOptions,components,rhs,KA0,KO0,F,SIGMA,jacobian
inv=pd.read_csv(I/'tables/terminal_model_inventory.csv')
raw=pd.read_csv(I/'data/model_cells.csv').set_index('sid')

def params(sid,kb=25,eps=.001,tau=300):
    row=raw.loc[sid].to_dict()
    row['eps']=float(eps)  # explicitly varied EXTERNAL exchange coefficient
    options=ModelOptions(coordinates='Y',
        lambda_s_per_s=0. if np.isinf(tau) else 1./float(tau),
        constant_bath_mM=float(kb),residual_r0=0.,
        recruitment_loading='original_signed')
    return row_params(row,'CONTROL',175,options)
