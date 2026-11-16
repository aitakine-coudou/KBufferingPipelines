"""Protocol-family addendum from frozen R9 matched-reference draws only.

No reference is refitted here. Joint draw indices and the healthy-animal target
weights are retained. All intervals condition on estimable frozen refits and on
measured target features; these are not unconditional calibration uncertainty.
"""
from __future__ import annotations
from dataclasses import dataclass
import json
import numpy as np
import pandas as pd
from scipy import stats
from .ingress import strict_bool

KEYS = ['Domain', 'Condition', 'ZT', 'AnimalID', 'Region']
EQUAL100 = ('2.5Hz_40s', '5Hz_20s', '10Hz_10s')
EXTENSION = ('10Hz_10s', '10Hz_30s')
PRIMARY = EQUAL100 + ('10Hz_30s',)
QUALIFICATION = ('Conditional on estimable saved reference refits and measured target features; '
                 'no guaranteed unconditional 95% coverage; no physical calibration certification')

@dataclass
class FamilyResults:
    animals: pd.DataFrame
    draws: np.ndarray


def _ci(v):
    x = np.asarray(v, float)
    x = x[np.isfinite(x)]
    return tuple(np.percentile(x, [2.5, 97.5])) if len(x) >= 2 else (np.nan, np.nan)


def validate_saved_reference(residuals, draws, folds):
    """Reject ambiguous row alignment or self/mismatched recorded training folds."""
    d = residuals.copy()
    needed = set(KEYS + ['ProtocolID', 'ReferenceRowID', 'PrimaryEligible', 'LogLoad',
                         'ResilienceResidual', 'ReferenceStatus'])
    if needed-set(d):
        raise ValueError(f'Missing frozen residual fields: {sorted(needed-set(d))}')
    if d[KEYS + ['ProtocolID', 'ReferenceRowID']].isna().any().any():
        raise ValueError('Missing reference row identity')
    if d.duplicated(KEYS+['ProtocolID']).any() or d.ReferenceRowID.duplicated().any():
        raise ValueError('Duplicate frozen protocol/reference row')
    if not d.ProtocolID.isin(PRIMARY).all():
        raise ValueError('Unexpected frozen primary protocol')
    if d.groupby('AnimalID')[['Condition', 'ZT']].nunique().gt(1).any().any():
        raise ValueError('Conflicting animal identity')
    if set(d.Condition)-{'Control', 'Epileptic'}:
        raise ValueError('Unexpected condition')
    d['PrimaryEligible'] = [strict_bool(v, field='PrimaryEligible') for v in d.PrimaryEligible]
    if draws.ndim != 2 or draws.shape[1] != len(d):
        raise ValueError('Saved draws do not align with frozen reference rows')
    if not np.array_equal(d.ReferenceRowID.to_numpy(int), np.arange(len(d))):
        raise ValueError('Frozen residual rows must retain original contiguous draw-column IDs')
    expected = set(PRIMARY)
    if any(set(q.ProtocolID) != expected for _, q in d.groupby(KEYS)):
        raise ValueError('Every animal-region must retain all four protocol status rows')
    byid = d.set_index('ReferenceRowID')
    foldgroups = {}
    for rid, fs in folds.groupby('ReferenceRowID', sort=False):
        if rid not in byid.index:
            raise ValueError('Fold references unknown residual row')
        r = byid.loc[rid]
        for _, f in fs.iterrows():
            for c in ['Domain', 'ZT', 'Region', 'ProtocolID']:
                if f[c] != r[c]:
                    raise ValueError('Saved reference fold stratum mismatch')
            if f.TargetAnimalID != r.AnimalID or f.TargetCondition != r.Condition:
                raise ValueError('Saved reference fold target mismatch')
            ids = json.loads(f.TrainingAnimalIDsJSON)
            if len(ids) != len(set(ids)) or int(f.NTraining) != len(ids):
                raise ValueError('Invalid training animal membership')
            if r.AnimalID in ids or str(f.OmittedAnimalID) in ids:
                raise ValueError('Self-inclusion in frozen reference fold')
            if r.Condition == 'Control' and f.OmittedAnimalID != r.AnimalID:
                raise ValueError('Control target is not its own omitted animal')
            same = d[d.Domain.eq(r.Domain) & d.ZT.eq(r.ZT) & d.Region.eq(r.Region)
                     & d.ProtocolID.eq(r.ProtocolID) & d.Condition.eq('Control')]
            if not set(ids) <= set(same.AnimalID):
                raise ValueError('Training identities outside exact matched healthy stratum')
        foldgroups[rid] = fs
    for _, r in d[d.PrimaryEligible].iterrows():
        fs = foldgroups.get(r.ReferenceRowID)
        if fs is None or not all(strict_bool(v, field='InTrainingLoadSupport') for v in fs.InTrainingLoadSupport):
            raise ValueError('Primary eligible row lacks supported saved folds')
        if not np.isfinite([r.LogLoad, r.ResilienceResidual]).all():
            raise ValueError('Eligible reference feature is not finite')
    return d


def _base(key, q, family, metric, B):
    r = dict(zip(KEYS, key))
    r.update(Family=family, Metric=metric, Value=np.nan, Eligible=False,
             Status='NOT_ESTIMABLE', MissingReason='', Units='dimensionless',
             ProtocolsRequired=';'.join(EQUAL100 if family=='EQUAL100_TEMPORAL_PATTERN' else EXTENSION),
             SupportedProtocols=';'.join(q.loc[q.PrimaryEligible, 'ProtocolID']),
             NProtocolPoints=0, BootstrapValidDraws=0, BootstrapRequestedDraws=B,
             ReferenceUncertaintyCI95Low=np.nan, ReferenceUncertaintyCI95High=np.nan,
             PredictorDefinition='log(recording-specific baseline-relative measured peak)',
             SourceReferenceRowIDsJSON=json.dumps(q.ReferenceRowID.astype(int).tolist()),
             ProtocolReferenceStatusJSON=json.dumps(dict(zip(q.ProtocolID, q.ReferenceStatus)), sort_keys=True),
             ProtocolReferenceControlNJSON=json.dumps(dict(zip(q.ProtocolID, q.get('ReferenceControlN', pd.Series(np.nan,index=q.index)))), sort_keys=True),
             DomainInterpretation=q.DomainInterpretation.iloc[0] if 'DomainInterpretation' in q else '',
             PhysicalCalibrationCertified=False, IntervalQualification=QUALIFICATION)
    for suffix in ['ReferenceTrainNMin', 'ReferenceTrainNMax', 'ReferenceFoldN', 'RepeatIDsUsed', 'NTrials']:
        if suffix in q:
            r['Protocol'+suffix+'JSON'] = json.dumps(dict(zip(q.ProtocolID, q[suffix])), sort_keys=True)
    return r


def _finish(rows, draws):
    d = pd.DataFrame(rows)
    d['BootstrapValidFraction'] = d.BootstrapValidDraws/d.BootstrapRequestedDraws
    d['BootstrapPrecisionStatus'] = np.where(d.BootstrapValidFraction.ge(.8),
                'AT_LEAST_80_PERCENT_VALID', 'QUALIFIED_LOW_VALID_REFIT_FRACTION')
    return FamilyResults(d, np.column_stack(draws))


def equal100_vulnerability(d, residual_draws):
    """Negative residual-vs-log-load slope, exactly all three equal-100 protocols."""
    B = residual_draws.shape[0]
    rows, allboot = [], []
    for key, q in d.groupby(KEYS, sort=True):
        q = q.set_index('ProtocolID').loc[list(PRIMARY)].reset_index()
        r = _base(key, q, 'EQUAL100_TEMPORAL_PATTERN', 'Equal100VulnerabilitySlope', B)
        s = q.set_index('ProtocolID').loc[list(EQUAL100)]
        r['NProtocolPoints'] = int(s.PrimaryEligible.sum())
        r.update(ConditionalOLSSE=np.nan, ConditionalOLSCI95Low=np.nan,
                 ConditionalOLSCI95High=np.nan, R2=np.nan, LogLoadMin=np.nan,
                 LogLoadMax=np.nan, LogLoadRange=np.nan)
        boot = np.full(B, np.nan)
        if not s.PrimaryEligible.all():
            missing = s[~s.PrimaryEligible]
            r['MissingReason'] = 'ALL_THREE_EQUAL100_SUPPORTED_REQUIRED: '+ ';'.join(
                str(p)+'='+str(v) for p,v in zip(missing.index,missing.ReferenceStatus))
        else:
            x = s.LogLoad.to_numpy(float)
            y = s.ResilienceResidual.to_numpy(float)
            xc = x-x.mean()
            r.update(LogLoadMin=float(x.min()),LogLoadMax=float(x.max()),LogLoadRange=float(np.ptp(x)))
            if np.ptp(x) <= 64*np.finfo(float).eps*max(1.,float(np.abs(x).max())):
                r['MissingReason'] = 'NOT_ESTIMABLE_LOAD_NO_VARIATION'
            else:
                fit = stats.linregress(xc,y)
                v = -float(fit.slope)
                se = float(fit.stderr)
                critical = stats.t.ppf(.975,1)
                ys = residual_draws[:,s.ReferenceRowID.to_numpy(int)]
                boot = -(ys@xc)/np.dot(xc,xc)
                boot[~np.isfinite(ys).all(axis=1)] = np.nan
                lo,hi = _ci(boot)
                r.update(Value=v, Eligible=True, Status='ESTIMATED_ALL_THREE_EQUAL100',
                         ConditionalOLSSE=se, ConditionalOLSCI95Low=v-critical*se,
                         ConditionalOLSCI95High=v+critical*se, R2=float(fit.rvalue**2),
                         ReferenceUncertaintyCI95Low=lo, ReferenceUncertaintyCI95High=hi,
                         BootstrapValidDraws=int(np.isfinite(boot).sum()))
        rows.append(r);allboot.append(boot)
    return _finish(rows,allboot)


def train_extension_residual(d, residual_draws):
    """Matched recovery-residual 10Hz30 minus 10Hz10; never exponentiated."""
    B = residual_draws.shape[0]
    rows, allboot = [], []
    for key,q in d.groupby(KEYS,sort=True):
        r = _base(key,q,'TRAIN_EXTENSION_10HZ','TrainExtensionRecoveryResidualDifference',B)
        s = q.set_index('ProtocolID').loc[list(EXTENSION)]
        r['NProtocolPoints'] = int(s.PrimaryEligible.sum())
        for p,label in [('10Hz_10s','Short10s'),('10Hz_30s','Long30s')]:
            r[label+'Residual'] = float(s.loc[p,'ResilienceResidual']) if s.loc[p,'PrimaryEligible'] else np.nan
            r[label+'LogLoad'] = float(s.loc[p,'LogLoad']) if np.isfinite(s.loc[p,'LogLoad']) else np.nan
        boot = np.full(B,np.nan)
        if not s.PrimaryEligible.all():
            r['MissingReason'] = 'BOTH_EXACT_PROTOCOL_REFERENCES_SUPPORTED_REQUIRED: '+ ';'.join(
                 str(p)+'='+str(v) for p,v in zip(s[~s.PrimaryEligible].index,s[~s.PrimaryEligible].ReferenceStatus))
        else:
            short,long = s.loc['10Hz_10s'],s.loc['10Hz_30s']
            boot = residual_draws[:,int(long.ReferenceRowID)]-residual_draws[:,int(short.ReferenceRowID)]
            lo,hi = _ci(boot)
            r.update(Value=float(long.ResilienceResidual-short.ResilienceResidual), Eligible=True,
                     Status='ESTIMATED_BOTH_PROTOCOLS_SUPPORTED',
                     ReferenceUncertaintyCI95Low=lo, ReferenceUncertaintyCI95High=hi,
                     BootstrapValidDraws=int(np.isfinite(boot).sum()))
        rows.append(r);allboot.append(boot)
    return _finish(rows,allboot)


def mixed_equal_comparison(equal, mixed, mixed_draws):
    """Same-animal mixed-minus-equal slope, paired at saved bootstrap draw index."""
    if mixed.duplicated(KEYS).any():
        raise ValueError('Duplicate mixed vulnerability row')
    if mixed_draws.shape != (equal.draws.shape[0],len(mixed)):
        raise ValueError('Mixed draw alignment mismatch')
    m = mixed.copy();m['_MixedDrawIndex'] = np.arange(len(m))
    rows = equal.animals.merge(m[KEYS+['VulnerabilitySlope','VulnerabilityStatus','NProtocolPoints',
                              'ProtocolsUsed','_MixedDrawIndex']],on=KEYS,how='left',
                              suffixes=('','_Mixed'),validate='one_to_one')
    B = equal.draws.shape[0]
    boots = np.full((B,len(rows)),np.nan)
    rows['Equal100Slope'] = rows.Value
    rows['MixedProtocolSlope'] = rows.VulnerabilitySlope
    rows['MixedIncludes30s'] = rows.ProtocolsUsed.fillna('').str.split(';').map(lambda x:'10Hz_30s' in x)
    rows['Equal100AbsoluteSlope'] = rows.Equal100Slope.abs()
    rows['MixedAbsoluteSlope'] = rows.MixedProtocolSlope.abs()
    rows['Equal100Sign'] = np.sign(rows.Equal100Slope)
    rows['MixedSign'] = np.sign(rows.MixedProtocolSlope)
    ok = rows.Eligible & rows.VulnerabilityStatus.eq('ESTIMATED') & np.isfinite(rows.MixedProtocolSlope)
    rows['Eligible'] = ok
    rows['Value'] = (rows.MixedProtocolSlope-rows.Equal100Slope).where(ok)
    rows['AbsoluteMagnitudeDifference'] = (rows.MixedAbsoluteSlope-rows.Equal100AbsoluteSlope).where(ok)
    rows['SignChanged'] = (rows.Equal100Sign.ne(rows.MixedSign)).where(ok)
    rows['Metric'] = 'MixedMinusEqual100VulnerabilitySlope'
    rows['Family'] = 'MATCHED_SCOPE_COMPARISON'
    rows['Status'] = np.where(ok,'ESTIMATED_SAME_ANIMAL_AND_SAVED_DRAW_SET','NOT_ESTIMABLE_MATCHED_SCOPE')
    rows.loc[~ok,'MissingReason'] = 'BOTH_EQUAL100_AND_MIXED_VULNERABILITY_REQUIRED'
    for i in rows.index[ok]:
        boots[:,i] = mixed_draws[:,int(rows.loc[i,'_MixedDrawIndex'])]-equal.draws[:,i]
    rows['BootstrapValidDraws'] = np.isfinite(boots).sum(axis=0)
    rows['BootstrapRequestedDraws'] = B
    ci = np.array([_ci(boots[:,i]) for i in range(len(rows))])
    rows['ReferenceUncertaintyCI95Low'],rows['ReferenceUncertaintyCI95High'] = ci[:,0],ci[:,1]
    rows['BootstrapValidFraction'] = rows.BootstrapValidDraws/B
    rows['BootstrapPrecisionStatus'] = np.where(rows.BootstrapValidFraction.ge(.8),
             'AT_LEAST_80_PERCENT_VALID','QUALIFIED_LOW_VALID_REFIT_FRACTION')
    return FamilyResults(rows.drop(columns=['_MixedDrawIndex']),boots)


def _weighted_mean(draws,weights):
    bad = ((weights>0)&~np.isfinite(draws)).any(axis=1)
    denominator = weights.sum(axis=1)
    with np.errstate(divide='ignore',invalid='ignore'):
        v = np.sum(np.where(weights>0,draws,0)*weights,axis=1)/denominator
    v[bad | (denominator==0)] = np.nan
    return v


def group_inference(results, residuals, healthy_counts, seed=20261018):
    """Animal-target and saved-refit uncertainty, exact pairing and no p-values.

    Reference source and Control target use the SAME saved healthy counts.
    Epileptic target counts are independently drawn by Domain/ZT, then shared
    across regions and endpoints. Across-ZT cohorts remain independent.
    """
    B = results[0].draws.shape[0]
    rng = np.random.default_rng(seed)
    schedules = {}
    for key,q in residuals.groupby(['Domain','ZT','Condition'],sort=True):
        ids = sorted(q.AnimalID.unique())
        if key[2]=='Control':
            source_ids,counts = healthy_counts[(key[0],key[1])]
            if (set(source_ids) != set(ids) or counts.shape != (B,len(ids))
                or not np.isfinite(counts).all() or (counts < 0).any()
                or not np.equal(counts,np.floor(counts)).all()
                or not np.equal(counts.sum(axis=1),len(ids)).all()):
                raise ValueError('Control target/reference bootstrap schedule mismatch')
            schedules[key]=(list(source_ids),counts)
        else:
            schedules[key]=(ids,rng.multinomial(len(ids),np.full(len(ids),1/len(ids)),size=B))
    rows=[]; saved_draws=[]
    def add(domain,zt,metric,family,name,point,boot,ns,policy,nc=0,ne=0,npairc=0,npaire=0):
        lo,hi = _ci(boot)
        if not np.isfinite(point) or any(n==0 for n in ns):
            status='NOT_ESTIMABLE_EMPTY_CONTRAST_CELL';plo,phi=np.nan,np.nan
        elif min(ns)<2:
            status='POINT_ESTIMATE_ONLY_N_LT_2_POPULATION_UNCERTAINTY_NOT_IDENTIFIABLE';plo,phi=np.nan,np.nan
        elif np.isfinite(boot).sum()<2:
            status='POINT_ESTIMATE_ONLY_INSUFFICIENT_VALID_REFITS';plo,phi=np.nan,np.nan
        else:
            status='CONDITIONAL_ANIMAL_AND_REFERENCE_BOOTSTRAP';plo,phi=lo,hi
        rows.append(dict(Domain=domain,ZT=zt,Metric=metric,Family=family,Contrast=name,Difference=point,
             CI95Low=plo,CI95High=phi,ConditionalEmpiricalBootstrapCI95Low=lo,
             ConditionalEmpiricalBootstrapCI95High=hi,N_Control=nc,N_Epileptic=ne,
             NPairedControl=npairc,NPairedEpileptic=npaire,ContributingCellNJSON=json.dumps(ns),
             InferenceStatus=status,PairingPolicy=policy,AnalysisUnit='animal',
             BootstrapValidDraws=int(np.isfinite(boot).sum()),BootstrapRequestedDraws=B,
             BootstrapValidFraction=float(np.isfinite(boot).mean()),
             BootstrapPrecisionStatus='AT_LEAST_80_PERCENT_VALID' if np.isfinite(boot).mean()>=.8 else 'QUALIFIED_LOW_VALID_REFIT_FRACTION',
             PValue=np.nan,PValueStatus='NOT_CALCULATED; no fixed-residual permutation',
             IntervalQualification=QUALIFICATION,PhysicalCalibrationCertified=False))
        saved_draws.append(boot)
    for result in results:
        d=result.animals.reset_index(drop=True);draws=result.draws
        metric=d.Metric.iloc[0];family=d.Family.iloc[0]
        cells={};pairs={}
        for (domain,zt,cond,region),q in d.groupby(['Domain','ZT','Condition','Region'],sort=True):
            q=q[q.Eligible & np.isfinite(q.Value)]
            ids,counts=schedules[(domain,zt,cond)]
            w=counts[:,[ids.index(a) for a in q.AnimalID]]
            cells[(domain,zt,cond,region)]=(float(q.Value.mean()) if len(q) else np.nan,
                _weighted_mean(draws[:,q.index],w),len(q),q)
        for (domain,zt),_ in d.groupby(['Domain','ZT'],sort=True):
            for region in ['DH','VH']:
                c=cells.get((domain,zt,'Control',region));e=cells.get((domain,zt,'Epileptic',region))
                if c is not None and e is not None:
                    add(domain,zt,metric,family,'Epileptic-Control_'+region,e[0]-c[0],e[1]-c[1],
                        [c[2],e[2]],'independent condition cohorts',c[2],e[2])
            for cond in ['Control','Epileptic']:
                dh=cells.get((domain,zt,cond,'DH'));vh=cells.get((domain,zt,cond,'VH'))
                if dh is None or vh is None:continue
                ids=sorted(set(dh[3].AnimalID)&set(vh[3].AnimalID))
                di=dh[3].set_index('AnimalID').loc[ids];vi=vh[3].set_index('AnimalID').loc[ids]
                qi={a:i for i,a in zip(d.index,d.AnimalID) if d.loc[i,'Domain']==domain and d.loc[i,'ZT']==zt and d.loc[i,'Condition']==cond and d.loc[i,'Region']=='DH'}
                vqi={a:i for i,a in zip(d.index,d.AnimalID) if d.loc[i,'Domain']==domain and d.loc[i,'ZT']==zt and d.loc[i,'Condition']==cond and d.loc[i,'Region']=='VH'}
                pdiff=draws[:,[vqi[a] for a in ids]]-draws[:,[qi[a] for a in ids]]
                source_ids,count=schedules[(domain,zt,cond)]
                boot=_weighted_mean(pdiff,count[:,[source_ids.index(a) for a in ids]])
                point=float(np.mean(vi.Value.to_numpy()-di.Value.to_numpy())) if ids else np.nan
                pairs[(domain,zt,cond)]=(point,boot,len(ids))
                add(domain,zt,metric,family,'VH-DH_'+cond,point,boot,[len(ids)],'same identified animal',
                    len(ids) if cond=='Control' else 0,len(ids) if cond=='Epileptic' else 0,
                    len(ids) if cond=='Control' else 0,len(ids) if cond=='Epileptic' else 0)
            c=pairs.get((domain,zt,'Control'));e=pairs.get((domain,zt,'Epileptic'))
            if c is not None and e is not None:
                add(domain,zt,metric,family,'(VH-DH)_Epileptic-Control',e[0]-c[0],e[1]-c[1],[c[2],e[2]],
                    'paired regional differences; independent conditions',c[2],e[2],c[2],e[2])
        for domain in sorted(d.Domain.unique()):
            zts=sorted(d.loc[d.Domain.eq(domain),'ZT'].unique())
            for i,za in enumerate(zts):
                for zb in zts[i+1:]:
                    for cond in ['Control','Epileptic']:
                        for region in ['DH','VH']:
                            a=cells.get((domain,za,cond,region));b=cells.get((domain,zb,cond,region))
                            if a is None or b is None:continue
                            add(domain,f'{zb}-{za}',metric,family,f'ZT{zb}-ZT{za}_{cond}_{region}',
                                b[0]-a[0],b[1]-a[1],[a[2],b[2]],'independent ZT cohorts',
                                min(a[2],b[2]) if cond=='Control' else 0,min(a[2],b[2]) if cond=='Epileptic' else 0)
    return pd.DataFrame(rows),np.column_stack(saved_draws),schedules
