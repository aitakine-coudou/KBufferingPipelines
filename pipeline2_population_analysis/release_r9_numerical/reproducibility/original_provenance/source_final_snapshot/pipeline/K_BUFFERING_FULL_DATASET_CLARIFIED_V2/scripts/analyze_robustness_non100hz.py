#!/usr/bin/env python3
"""Primary K robustness using only 2.5/5/10-Hz challenge protocols.

100 Hz is excluded. A slope needs at least three distinct protocols. Outputs
include protocols used, R², and leave-one-protocol-out sensitivity when four
points are available.
"""
from __future__ import annotations
import argparse,itertools,json,math
from pathlib import Path
import sys

# Shared admission contract in the complementary base engine.
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src"))
from kbuffer_full.ingress import admit_rows
from kbuffer_full.challenge_slopes import fit_challenge_slopes
import numpy as np,pandas as pd
from scipy import stats

PRIMARY=['2.5Hz_40s','5Hz_20s','10Hz_10s','10Hz_30s']

def exact_perm(a,b):
    a=np.asarray(a,float);b=np.asarray(b,float);pool=np.r_[a,b];n=len(a);obs=abs(b.mean()-a.mean());vals=[]
    for ix in itertools.combinations(range(len(pool)),n):
        mask=np.zeros(len(pool),bool);mask[list(ix)]=1;vals.append(abs(pool[~mask].mean()-pool[mask].mean()))
    return float(np.mean(np.asarray(vals)>=obs-1e-15))

def boot2(a,b,B,rng):
    return np.asarray([rng.choice(b,len(b),replace=True).mean()-rng.choice(a,len(a),replace=True).mean() for _ in range(B)])

def fit(g):
    results = fit_challenge_slopes(g)
    result = results[results.Model.eq('Robustness')]
    if len(result) != 1:
        raise ValueError('Robustness fit requires exactly one animal-region-domain')
    row = result.iloc[0]
    return row.to_dict() if row.FitStatus == 'ESTIMATED' else None

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--protocol-features',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);ap.add_argument('--bootstrap',type=int,default=20000);ap.add_argument('--seed',type=int,default=20260902);args=ap.parse_args();args.output.mkdir(parents=True,exist_ok=True);rng=np.random.default_rng(args.seed)
    d=admit_rows(pd.read_csv(args.protocol_features,dtype={'DateCode':str}), kind='protocol');d=d[d.ProtocolID.isin(PRIMARY)&d.ExtensionUsable.fillna(False)].copy();rows=[]
    for key,g in d.groupby(['Domain','Condition','ZT','AnimalID','DateCode','Region']):
        r=fit(g)
        if r:rows.append(dict(zip(['Domain','Condition','ZT','AnimalID','DateCode','Region'],key))|r)
    a=pd.DataFrame(rows);a.to_csv(args.output/'animal_region_robustness_non100hz.csv',index=False)
    summaries=[];inter=[]
    B=args.bootstrap
    for (domain,zt),q in a.groupby(['Domain','ZT']):
        for (cond,reg),g in q.groupby(['Condition','Region']):
            x=g.RobustnessAbsSlope.dropna().to_numpy();boot=np.asarray([rng.choice(x,len(x),replace=True).mean() for _ in range(B)]) if len(x)>1 else np.array([])
            summaries.append({'Domain':domain,'ZT':zt,'Condition':cond,'Region':reg,'N':len(x),'Mean':x.mean() if len(x) else np.nan,'Median':np.median(x) if len(x) else np.nan,'SD':x.std(ddof=1) if len(x)>1 else np.nan,'BootstrapCI95Low':np.quantile(boot,.025) if len(boot) else np.nan,'BootstrapCI95High':np.quantile(boot,.975) if len(boot) else np.nan})
        ds={}
        for cond in ['Control','Epileptic']:
            w=q[q.Condition==cond].pivot_table(index='AnimalID',columns='Region',values='RobustnessAbsSlope')
            if {'DH','VH'}.issubset(w.columns):
                w=w.dropna(subset=['DH','VH']); ds[cond]=(w['VH']-w['DH']).to_numpy()
            else:
                ds[cond]=np.array([])
        if all(len(ds.get(c,[])) for c in ['Control','Epileptic']):
            b=boot2(ds['Control'],ds['Epileptic'],B,rng);inter.append({'Domain':domain,'ZT':zt,'NControlPaired':len(ds['Control']),'NEpilepticPaired':len(ds['Epileptic']),'MeanVHminusDH_Control':ds['Control'].mean(),'MeanVHminusDH_Epileptic':ds['Epileptic'].mean(),'ConditionRegionInteraction':ds['Epileptic'].mean()-ds['Control'].mean(),'BootstrapCI95Low':np.quantile(b,.025),'BootstrapCI95High':np.quantile(b,.975),'ExactPermutationP':exact_perm(ds['Control'],ds['Epileptic'])})
    pd.DataFrame(summaries).to_csv(args.output/'robustness_group_summaries_non100hz.csv',index=False);pd.DataFrame(inter).to_csv(args.output/'robustness_condition_region_interactions_non100hz.csv',index=False)
    status={'Status':'SUCCESS','AnimalRegionSlopes':len(a),'MinimumProtocols':3,'Protocols':PRIMARY,'Uses100Hz':False};(args.output/'ROBUSTNESS_SUMMARY.json').write_text(json.dumps(status,indent=2));print(json.dumps(status,indent=2))
if __name__=='__main__':main()
