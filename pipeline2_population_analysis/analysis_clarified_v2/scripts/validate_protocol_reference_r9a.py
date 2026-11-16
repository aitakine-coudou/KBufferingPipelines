#!/usr/bin/env python3
"""Independent NumPy audit of saved-draw protocol-reference addendum outputs."""
import argparse
import hashlib
import json
import re
from pathlib import Path
import numpy as np
import pandas as pd

KEYS=['Domain','Condition','ZT','AnimalID','Region']
EQ=['2.5Hz_40s','5Hz_20s','10Hz_10s']


def check(a,b):
    a=np.asarray(a,float);b=np.asarray(b,float)
    assert a.shape==b.shape,(a.shape,b.shape)
    assert np.array_equal(np.isfinite(a),np.isfinite(b)),'Changed missingness'
    finite=np.isfinite(a)
    if finite.any():
        np.testing.assert_allclose(a[finite],b[finite],rtol=1e-10,atol=1e-10)
        return float(np.abs(a[finite]-b[finite]).max())
    return 0.


def wm(v,w):
    out=np.full(v.shape[0],np.nan)
    den=w.sum(axis=1)
    valid=(den>0)&~((w>0)&~np.isfinite(v)).any(axis=1)
    out[valid]=np.nansum(v[valid]*w[valid],axis=1)/den[valid]
    return out


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--reference',type=Path,required=True);p.add_argument('--addendum',type=Path,required=True)
    a=p.parse_args();r=a.reference;o=a.addendum
    d=pd.read_csv(r/'protocol_resilience_residuals.csv');za=np.load(r/'reference_uncertainty_draws.npz');z={k:za[k] for k in za.files}
    aa=np.load(o/'protocol_family_reference_draws.npz');arr={k:aa[k] for k in aa.files}
    md=pd.read_csv(r/'animal_vulnerability_slopes.csv')
    groups=pd.read_csv(o/'protocol_reference_group_contrasts.csv')
    targets=np.load(o/'target_animal_counts.npz')
    schedules={(x['Domain'],x['ZT'],x['Condition']):(x['AnimalIDs'],targets[x['ArrayKey']])
            for x in json.loads((o/'target_animal_schedule.json').read_text())}
    B=z['resilience'].shape[0];maxpoint=maxdraw=maxgroup=0.
    names=[('equal100_vulnerability','equal100_vulnerability'),
           ('train_extension_recovery_residual','train_extension_recovery_residual'),
           ('matched_mixed_equal100_vulnerability','mixed_minus_equal100_vulnerability')]
    tables={};foldschecked=0
    for tabname,drawkey in names:
        q=pd.read_csv(o/(tabname+'.csv'));tables[q.Metric.iloc[0]]=(q,arr[drawkey])
        assert len(q)==176 and not q.duplicated(KEYS).any()
        vals=[];boots=[]
        for _,row in q.iterrows():
            s=d
            for k in KEYS:s=s[s[k].eq(row[k])]
            s=s.set_index('ProtocolID')
            expected=np.nan;b=np.full(B,np.nan)
            if tabname=='equal100_vulnerability':
                use=s.loc[EQ]
                if use.PrimaryEligible.all() and np.ptp(use.LogLoad)>1e-10:
                    x=use.LogLoad.to_numpy();y=use.ResilienceResidual.to_numpy()
                    expected=-np.polyfit(x,y,1)[0]
                    xc=x-x.mean();yd=z['resilience'][:,use.ReferenceRowID.to_numpy(int)]
                    b=-np.sum(yd*xc[None,:],axis=1)/np.sum(xc**2)
            elif tabname=='train_extension_recovery_residual':
                use=s.loc[['10Hz_10s','10Hz_30s']]
                if use.PrimaryEligible.all():
                    expected=use.ResilienceResidual.iloc[1]-use.ResilienceResidual.iloc[0]
                    b=z['resilience'][:,int(use.ReferenceRowID.iloc[1])]-z['resilience'][:,int(use.ReferenceRowID.iloc[0])]
            else:
                eq=tables['Equal100VulnerabilitySlope'][0]
                mask=np.ones(len(eq),bool)
                mm=np.ones(len(md),bool)
                for k in KEYS:mask &= eq[k].eq(row[k]);mm &= md[k].eq(row[k])
                ei=int(np.flatnonzero(mask)[0]);mi=int(np.flatnonzero(mm)[0])
                if np.isfinite(eq.Value.iloc[ei]) and md.VulnerabilityStatus.iloc[mi]=='ESTIMATED':
                    expected=md.VulnerabilitySlope.iloc[mi]-eq.Value.iloc[ei]
                    b=z['vulnerability'][:,mi]-tables['Equal100VulnerabilitySlope'][1][:,ei]
            vals.append(expected);boots.append(b)
        expected=np.array(vals);expectedb=np.column_stack(boots)
        maxpoint=max(maxpoint,check(expected,q.Value));maxdraw=max(maxdraw,check(expectedb,arr[drawkey]))
        assert np.array_equal(q.Eligible.to_numpy(),np.isfinite(expected))
        assert q.loc[~q.Eligible,'MissingReason'].notna().all()
        assert not q.PhysicalCalibrationCertified.any()
    for gi,g in groups.iterrows():
        q,draw=tables[g.Metric]
        domain=g.Domain
        def cell(zt,cond,region):
            s=q[q.Domain.eq(domain)&q.ZT.eq(int(zt))&q.Condition.eq(cond)&q.Region.eq(region)&q.Eligible]
            ids,c=schedules[(domain,int(zt),cond)]
            weights=c[:,[ids.index(x) for x in s.AnimalID]]
            return float(s.Value.mean()) if len(s) else np.nan,wm(draw[:,s.index],weights),len(s)
        def pair(zt,cond):
            dh=q[q.Domain.eq(domain)&q.ZT.eq(int(zt))&q.Condition.eq(cond)&q.Region.eq('DH')&q.Eligible]
            vh=q[q.Domain.eq(domain)&q.ZT.eq(int(zt))&q.Condition.eq(cond)&q.Region.eq('VH')&q.Eligible]
            ids=sorted(set(dh.AnimalID)&set(vh.AnimalID))
            di=[int(dh[dh.AnimalID.eq(x)].index[0]) for x in ids]
            vi=[int(vh[vh.AnimalID.eq(x)].index[0]) for x in ids]
            source,c=schedules[(domain,int(zt),cond)]
            v=draw[:,vi]-draw[:,di]
            return float(np.mean(q.Value.iloc[vi].to_numpy()-q.Value.iloc[di].to_numpy())) if ids else np.nan,wm(v,c[:,[source.index(x) for x in ids]]),len(ids)
        label=g.Contrast
        if label.startswith('Epileptic-Control_'):
            reg=label.rsplit('_',1)[1];c=cell(g.ZT,'Control',reg);e=cell(g.ZT,'Epileptic',reg)
            point=e[0]-c[0];boot=e[1]-c[1];ns=[c[2],e[2]]
        elif label.startswith('VH-DH_'):
            cond=label.split('_',1)[1];point,boot,n=pair(g.ZT,cond);ns=[n]
        elif label=='(VH-DH)_Epileptic-Control':
            c=pair(g.ZT,'Control');e=pair(g.ZT,'Epileptic')
            point=e[0]-c[0];boot=e[1]-c[1];ns=[c[2],e[2]]
        else:
            m=re.fullmatch(r'ZT(\d+)-ZT(\d+)_(Control|Epileptic)_(DH|VH)',label);assert m,label
            zb,za,cond,reg=m.groups();aa=cell(za,cond,reg);bb=cell(zb,cond,reg)
            point=bb[0]-aa[0];boot=bb[1]-aa[1];ns=[aa[2],bb[2]]
        assert json.loads(g.ContributingCellNJSON)==ns
        maxgroup=max(maxgroup,check([point],[g.Difference]),check(boot,arr['group_contrasts'][:,gi]))
        valid=boot[np.isfinite(boot)]
        assert len(valid)==g.BootstrapValidDraws
        if len(valid)>=2:
            lo,hi=np.percentile(valid,[2.5,97.5])
            maxgroup=max(maxgroup,check([lo,hi],[g.ConditionalEmpiricalBootstrapCI95Low,g.ConditionalEmpiricalBootstrapCI95High]))
        if min(ns)<2 or not np.isfinite(point):
            assert not np.isfinite([g.CI95Low,g.CI95High]).any()
        else:
            maxgroup=max(maxgroup,check([lo,hi],[g.CI95Low,g.CI95High]))
        assert np.isnan(g.PValue)
    # Saved source hashes are unchanged after execution.
    for _,m in pd.read_csv(o/'FROZEN_REFERENCE_INPUT_SHA256.csv').iterrows():
        assert hashlib.sha256(Path(m.Input).read_bytes()).hexdigest()==m.SHA256
    report=dict(Status='PASS',AnimalRowsPerEndpoint=176,EndpointsChecked=3,GroupContrastsChecked=len(groups),
        SavedJointDraws=B,MaximumPointError=maxpoint,MaximumAnimalDrawError=maxdraw,MaximumGroupError=maxgroup,
        UnchangedFrozenReferenceInputs=True,NoProductionEstimatorImported=True,NoReferenceRefit=True,
        NoRawRecordingRead=True,PhysicalCalibrationCertified=False)
    (o/'INDEPENDENT_VALIDATION.json').write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))


if __name__=='__main__':main()
