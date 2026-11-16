"""Full-cohort aggregation and challenge interfaces; original estimators retained.

Source admission and metric QC precede this module. Technical trials are never
biological observations, and model variables must share eligible trial IDs.
"""
from __future__ import annotations
import json
import itertools
import numpy as np
import pandas as pd
from .ingress import authority,strict_bool,identities
from .metric_eligibility import KEYS,METRICS
from .scoped_zt3 import GROUP,aggregate_metrics
from .challenge_slopes import _fit,PRIMARY

MODEL_SPECS={
    'Robustness':('PeakAmplitude','EF_AccumulationOverClearance'),
    'ClearanceAmplitude':('PeakAmplitude','ClearanceRate_75_25'),
    'ClearanceRise':('AccumulationRate_25_75','ClearanceRate_75_25'),
    'WallraffRecoveryAmplitude':('PeakAmplitude','T1e_Direct_s'),
    'BuskilaClearanceAmplitude_90_10':('PeakAmplitude','BuskilaClearanceRate_90_10'),
    'AccumulationClearance_10_90':('BuskilaAccumulationRate_10_90','BuskilaClearanceRate_90_10'),
}
EXTRAS=['TimeToPeakFromStim_s','T50_Direct_s','BuskilaAccumulationRate_10_90',
        'BuskilaClearanceRate_90_10','PeakOverTau_ClearanceRate','NegativeExposureMagnitude',
        'AUC_NegativePositive_Ratio_Fixed','EBF_AccumulationDominance','ReturnDelayFromPeak_s']

def affirmative(values):
    return pd.Series([strict_bool(v,field='Eligible',optional=True) for v in values],index=values.index,dtype='boolean').eq(True).fillna(False)

def validate_population_eligibility(frame):
    d=identities(frame);policy=authority();policy=policy[policy.FinalPrimaryInclude].set_index('AnimalID')
    if not d.AnimalID.isin(policy.index).all():raise ValueError('Excluded or orphan population metric identity')
    if not d.Domain.isin(['VoltagePXP','HistoricalAppliedK']).all():raise ValueError('Explicit numerical analysis domain required')
    if not d.ProtocolID.isin(PRIMARY).all():raise ValueError('Only four primary protocols admitted')
    if d.duplicated(KEYS+['Metric']).any():raise ValueError('Duplicate metric/trial identity')
    for r in d.itertuples():
        if r.Region not in policy.loc[r.AnimalID,'ExpectedRegions'].split(';'):raise ValueError('Unexpected region for animal')
        if int(r.Repeat) not in [1,2] or float(r.Repeat)!=int(r.Repeat):raise ValueError('Invalid technical repeat')
        unit='hKU' if r.Domain=='HistoricalAppliedK' else 'V'
        if r.Units not in {unit,unit+'/s',unit+'*s','s','dimensionless'}:raise ValueError('Metric domain/unit conflict')
    d['Eligible']=[strict_bool(v,field='Eligible') for v in d.Eligible]
    if (d.Eligible & ~np.isfinite(pd.to_numeric(d.Value,errors='coerce'))).any():raise ValueError('Eligible metric must be finite')
    return d

def expected_protocols(domains=('VoltagePXP','HistoricalAppliedK')):
    policy=authority();rows=[]
    for r in policy[policy.FinalPrimaryInclude].to_dict('records'):
        for region in r['ExpectedRegions'].split(';'):
            for proto in PRIMARY:
                for domain in domains:
                    rows.append({k:r[k] for k in ['Condition','ZT','DateCode','AnimalID']}|{'Region':region,'ProtocolID':proto,'Domain':domain})
    out=pd.DataFrame(rows);assert len(out)==352*len(domains)
    return out

def supplemental_eligibility(trace,core):
    """Expose existing producer features with explicit existing landmark gates.

    No finite scalar alone establishes source or QC validity. Edited250127
    trials are not admitted to new endpoints without separate invariance proof.
    """
    if trace.duplicated(KEYS).any():raise ValueError('Duplicate source trace')
    flags=core.pivot(index=KEYS,columns='Metric',values='Eligible')
    rows=[]
    for r in trace.to_dict('records'):
        identity=tuple(r[k] for k in KEYS)
        q=flags.loc[identity]
        ok=lambda name:strict_bool(q[name],field=name) is True
        def num(name):
            try:v=float(r.get(name,np.nan));return v if np.isfinite(v) else np.nan
            except (TypeError,ValueError):return np.nan
        units='hKU' if r['Domain']=='HistoricalAppliedK' else 'V'
        peak=num('PeakTime_s');end=num('TraceEnd_s');onset=num('StimOnset_s')
        rise=onset<=num('RiseLowTime_10_90_s')<num('RiseHighTime_10_90_s')<=peak
        decay=peak<=num('DecayHighTime_10_90_s')<num('DecayLowTime_10_90_s')<=end
        negative=num('K_AUC_Fixed_NegativeMagnitude_hKU_s' if units=='hKU' else 'K_AUC_Fixed_NegativeMagnitude_sensorVs')
        vals={
            'TimeToPeakFromStim_s':(num('TimeToPeakFromStim_s'),ok('PeakAmplitude') and 0<=num('TimeToPeakFromStim_s')<=end-onset,'s'),
            'T50_Direct_s':(num('T50_Direct_s'),ok('PeakAmplitude') and 0<num('T50_Direct_s')<=end-peak,'s'),
            'BuskilaAccumulationRate_10_90':(num('BuskilaAccumulationRate_10_90'),ok('PeakAmplitude') and rise and num('BuskilaAccumulationRate_10_90')>0,units+'/s'),
            'BuskilaClearanceRate_90_10':(num('BuskilaClearanceRate_90_10'),ok('PeakAmplitude') and decay and num('BuskilaClearanceRate_90_10')>0,units+'/s'),
            'PeakOverTau_ClearanceRate':(num('PeakOverTau_ClearanceRate'),ok('PeakAmplitude') and ok('TauDecay_s') and num('PeakOverTau_ClearanceRate')>0,units+'/s'),
            'NegativeExposureMagnitude':(negative,ok('PositiveExposure') and negative>=0,units+'*s'),
            'AUC_NegativePositive_Ratio_Fixed':(num('AUC_NegativePositive_Ratio_Fixed'),ok('PositiveExposure') and num('PositiveExposure')>0 and negative>=0 and num('AUC_NegativePositive_Ratio_Fixed')>=0,'dimensionless'),
            'EBF_AccumulationDominance':(num('EBF_AccumulationDominance'),ok('EF_AccumulationOverClearance') and -1<num('EBF_AccumulationDominance')<1,'dimensionless'),
            'ReturnDelayFromPeak_s':(num('ReturnToBaseline_s')-peak,ok('PeakAmplitude') and peak<num('ReturnToBaseline_s')<=end,'s'),
        }
        edit=r.get('SourceDecision','') in {'250127_DH_PREFACTOR_UNRESOLVED','250127_VH_DOUBLE_DIVISION_UNRESOLVED'}
        for metric,(value,valid,unit) in vals.items():
            admitted=bool(valid and np.isfinite(value) and not edit)
            rows.append({k:r[k] for k in KEYS}|{'Metric':metric,'Value':value,'Eligible':admitted,'Units':unit,'EligibilityStatus':'ESTIMABLE_EXISTING_FEATURE' if admitted else 'INELIGIBLE','Reason':'EXISTING_PRODUCER_FEATURE_AND_LANDMARK_QC' if admitted else 'NEW_ENDPOINT_UNVERIFIED_UNDER_SOURCE_EDIT' if edit else 'SOURCE_CORE_OR_ENDPOINT_LANDMARK_QC_FAILED','MetricQCPassed':bool(valid and np.isfinite(value)),'PhysicalAdmission':False})
    return pd.DataFrame(rows)

def aggregate_population(eligibility,trace):
    """Keep every352slot/metric/domain record, even without a recorded wave."""
    eligibility=validate_population_eligibility(eligibility)
    a=aggregate_metrics(eligibility)
    metrics=eligibility[['Domain','Metric','Units']].drop_duplicates()
    grid=expected_protocols(tuple(sorted(eligibility.Domain.unique()))).merge(metrics,on='Domain',validate='many_to_many')
    out=grid.merge(a,on=GROUP+['Metric','Units'],how='left',validate='one_to_one')
    out['NEligibleTrials']=out.NEligibleTrials.fillna(0).astype(int)
    out['NAvailableTrials']=out.NAvailableTrials.fillna(0).astype(int)
    out['MetricStatus']=out.MetricStatus.fillna('NOT_ESTIMABLE')
    out['ExcludedReasons']=out.ExcludedReasons.fillna('NO_ADMITTED_RECORDED_SOURCE_FOR_PROTOCOL')
    out['RepeatIDsUsed']=out.RepeatIDsUsed.fillna('')
    out['Eligible']=out.NEligibleTrials.gt(0)&np.isfinite(out.Value)
    out['NTrials']=out.NEligibleTrials
    out['MissingReason']=np.where(out.Eligible,'',out.ExcludedReasons)
    out['PhysicalAdmission']=False
    extra=[]
    for keys,g in eligibility.groupby(GROUP+['Metric'],dropna=False):
        q=g[affirmative(g.Eligible)];v=pd.to_numeric(q.Value,errors='coerce').dropna().to_numpy(float)
        extra.append(dict(zip(GROUP+['Metric'],keys))|{'TechnicalSD':float(v.std(ddof=1)) if len(v)>=2 else np.nan,'TechnicalSE':float(v.std(ddof=1)/np.sqrt(len(v))) if len(v)>=2 else np.nan,'TechnicalLogSD':float(np.log(v).std(ddof=1)) if len(v)>=2 and (v>0).all() else np.nan,'TechnicalUncertaintyStatus':'ESTIMATED_FROM_TECHNICAL_REPEATS' if len(v)>=2 else 'ONE_TRIAL_NO_TECHNICAL_VARIANCE_ESTIMATE' if len(v)==1 else 'NO_VALID_TRIAL'})
    out=out.merge(pd.DataFrame(extra),on=GROUP+['Metric'],how='left',validate='one_to_one')
    out['TechnicalUncertaintyStatus']=out.TechnicalUncertaintyStatus.fillna('NO_VALID_TRIAL')
    for r in out[out.Eligible].itertuples():
        if r.NTrials<1:raise AssertionError('One trial rule violated')
    return out

def joint_model_protocols(eligibility,trace,variables,model):
    """Predictor/response aggregate exactly the same admitted technical trials."""
    eligibility=validate_population_eligibility(eligibility)
    unique=list(dict.fromkeys(variables));q=eligibility[eligibility.Metric.isin(unique)].copy()
    joint=q.groupby(KEYS).agg(NVariables=('Metric','nunique'),AllEligible=('Eligible',lambda x:bool(affirmative(x).all()))).reset_index()
    joint['ModelEligible']=joint.NVariables.eq(len(unique))&joint.AllEligible
    q=q.merge(joint[KEYS+['ModelEligible']],on=KEYS,validate='many_to_one');q['Eligible']=q.ModelEligible
    a=aggregate_metrics(q);wide=a.pivot(index=GROUP,columns='Metric',values='Value').reset_index()
    detail=a.groupby(GROUP,dropna=False).agg(NEligibleTrials=('NEligibleTrials','min'),RepeatIDsUsed=('RepeatIDsUsed','first')).reset_index()
    wide=wide.merge(detail,on=GROUP,validate='one_to_one')
    # Expected protocol rows remain explicit instead of vanishing when a model
    # has no valid trial in one or all protocols of an animal-region.
    wide=expected_protocols(tuple(sorted(eligibility.Domain.unique()))).merge(wide,on=GROUP,how='left',validate='one_to_one')
    wide['NEligibleTrials']=wide.NEligibleTrials.fillna(0).astype(int);wide['RepeatIDsUsed']=wide.RepeatIDsUsed.fillna('')
    wide['ExtensionUsable']=wide.NEligibleTrials.gt(0);wide['StrictEvokedSelected']=wide.ExtensionUsable
    meta=[]
    for ident,g in wide.groupby(GROUP,dropna=False):
        sel=trace.copy()
        for k,v in zip(GROUP,ident):sel=sel[sel[k].eq(v)]
        allowed={int(x) for x in str(g.RepeatIDsUsed.iloc[0]).split(';') if x};sel=sel[sel.Repeat.isin(allowed)]
        scales=sorted(sel.SourceScaleID.dropna().unique()) if 'SourceScaleID' in sel else []
        source=sorted(sel.SourceType.dropna().unique()) if 'SourceType' in sel else []
        h=ident[-1]=='HistoricalAppliedK'
        meta.append(dict(zip(GROUP,ident))|{'Units':'hKU' if h else 'V','SourceScaleID':scales[0] if len(scales)==1 else pd.NA,'SelectedSourceTypes':';'.join(source),'SourceIdentityVerified':bool(len(sel)),'HistoricalTransformationSupported':bool(len(sel) and h),'PhysicalCalibrationValidated':False,'CalibrationValid':False,'SourceChannelValidated':bool(len(sel) and ('SourceChannelValidated' not in sel or affirmative(sel.SourceChannelValidated).all())),'CommonVoltageCoordinateVerified':bool(len(sel) and 'CommonVoltageCoordinateVerified' in sel and affirmative(sel.CommonVoltageCoordinateVerified).all())})
    wide=wide.merge(pd.DataFrame(meta),on=GROUP,validate='one_to_one');wide['Model']=model
    return wide

def challenge_fits(eligibility,trace):
    protocols=[];fits=[]
    for model,(x,y) in MODEL_SPECS.items():
        p=joint_model_protocols(eligibility,trace,(x,y),model);protocols.append(p)
        for ident,g in p.groupby(['Domain','Condition','ZT','DateCode','AnimalID','Region'],dropna=False):
            record=dict(zip(['Domain','Condition','ZT','DateCode','AnimalID','Region'],ident))
            q=g[g.ExtensionUsable].copy()
            # The existing fitter carries explicit statuses for zero/one/two
            # valid protocols. Its numerical OLS estimator is reused unchanged.
            fit=_fit(q if len(q) else g,model,x,y)
            xunit='hKU' if ident[0]=='HistoricalAppliedK' else 'V'
            fit['PredictorReferenceUnits']=xunit if x=='PeakAmplitude' else xunit+'/s'
            fit['ResponseReferenceUnits']='dimensionless' if y=='EF_AccumulationOverClearance' else 's' if y.endswith('_s') else xunit+'/s'
            fit['PhysicalAdmission']=False
            record.update(fit);fits.append(record)
    return pd.concat(protocols,ignore_index=True),pd.DataFrame(fits)

def reference_protocols(eligibility,trace):
    p=joint_model_protocols(eligibility,trace,('PeakAmplitude','T1e_Direct_s'),'HealthyRecoveryReference')
    rows=[]
    for r in p.to_dict('records'):
        for metric in ['PeakAmplitude','T1e_Direct_s']:
            rows.append({k:r[k] for k in GROUP}|{'Metric':metric,'Value':r.get(metric,np.nan),'Units':('hKU' if r['Domain']=='HistoricalAppliedK' else 'V') if metric=='PeakAmplitude' else 's','Eligible':bool(r['ExtensionUsable']),'NTrials':r['NEligibleTrials'],'NEligibleTrials':r['NEligibleTrials'],'RepeatIDsUsed':r['RepeatIDsUsed'],'MissingReason':'' if r['ExtensionUsable'] else 'NO_COMMON_ELIGIBLE_PEAK_AND_T1e_TRIAL'})
    return pd.DataFrame(rows)


def technical_challenge_uncertainty(eligibility,fits):
    """Exact empirical trial-bootstrap distribution, conditional on protocol set.

    A two-trial protocol has three unique bootstrap means with weights .25,
    .5,.25. The same sampled trial indices feed both model variables. One-trial
    protocols remain fixed; no uncertainty is invented for them. Quantiles are
    measurement-repeat sensitivity, never biological confidence intervals.
    """
    e=validate_population_eligibility(eligibility);rows=[]
    for f in fits.to_dict('records'):
        identity={k:f[k] for k in ['Domain','Condition','ZT','DateCode','AnimalID','Region','Model']}
        r=identity|{'Status':'POINT_FIT_NOT_ESTIMABLE','UncertaintyType':'EXACT_EMPIRICAL_TECHNICAL_TRIAL_BOOTSTRAP_CONDITIONAL_ON_FIXED_PROTOCOLS',
                    'BiologicalCI':False,'TechnicalSlopeQ025':np.nan,'TechnicalSlopeQ975':np.nan,
                    'TechnicalSignChangeProbability':np.nan,'NExactBootstrapStates':0,'NRepeatInformativeProtocols':0}
        if f['FitStatus']!='ESTIMATED':rows.append(r);continue
        xname,yname=MODEL_SPECS[f['Model']];q=e.copy()
        for k in ['Domain','Condition','ZT','AnimalID','Region']:q=q[q[k].eq(f[k])]
        q=q[q.Metric.isin([xname,yname])]
        q=q.pivot(index=['ProtocolID','Repeat'],columns='Metric',values=['Value','Eligible'])
        options=[];ninfo=0
        for protocol in f['ProtocolsUsed'].split(';'):
            p=q.loc[protocol];good=p[('Eligible',xname)].eq(True)&p[('Eligible',yname)].eq(True)
            p=p[good];x=p[('Value',xname)].to_numpy(float);y=p[('Value',yname)].to_numpy(float)
            if len(x)==1:options.append([(x[0],y[0],1.)])
            elif len(x)==2:
                ninfo+=1
                ym=float(np.sqrt(y.prod())) if yname=='EF_AccumulationOverClearance' else float(y.mean())
                options.append([(x[0],y[0],.25),(float(x.mean()),ym,.5),(x[1],y[1],.25)])
            else:raise ValueError('Challenge technical bootstrap expects one or two common eligible trials')
        r['NRepeatInformativeProtocols']=ninfo
        if not ninfo:r['Status']='NO_REPEAT_BASED_UNCERTAINTY_IDENTIFIABLE';rows.append(r);continue
        values=[];weights=[];invalid=0.
        for state in itertools.product(*options):
            x,y,w=np.asarray(state,float).T;weight=float(w.prod());lx=np.log(x);ly=np.log(y);xc=lx-lx.mean()
            denominator=float(xc@xc)
            if denominator<=64*np.finfo(float).eps*max(1.,float(np.max(np.abs(lx))))**2:
                invalid+=weight;continue
            values.append(float(xc@(ly-ly.mean())/denominator));weights.append(weight)
        r.update(NExactBootstrapStates=len(values),InvalidBootstrapProbability=invalid)
        if values:
            order=np.argsort(values);v=np.asarray(values)[order];w=np.asarray(weights)[order];cdf=np.cumsum(w)/w.sum()
            r.update(Status='ESTIMATED_CONDITIONAL_TECHNICAL_SENSITIVITY',
                     TechnicalSlopeQ025=float(v[np.searchsorted(cdf,.025)]),TechnicalSlopeQ975=float(v[np.searchsorted(cdf,.975)]),
                     TechnicalSignChangeProbability=float(w[v*float(f['SignedSlope'])<0].sum()/w.sum()))
        else:r['Status']='ALL_TECHNICAL_BOOTSTRAP_STATES_UNIDENTIFIABLE'
        rows.append(r)
    return pd.DataFrame(rows)
