"""Exploratory protocol-family contrasts from immutable R9 animal measurements.

No recording decoding, source decisions, feature extraction or calibration.
Protocol contrasts are animal observations; technical repeats across protocols
are never assumed paired. Existing R9 inference arithmetic is reused.
"""
import json
import numpy as np
import pandas as pd
from .population_inference_r9 import (validate_animal_metrics, population_contrasts,
    group_summaries, _contrast, _adjust, stable_seed, leave_one_animal_out)

ID=['Domain','Condition','ZT','AnimalID','Region']
SHORT='10Hz_10s';LONG='10Hz_30s'
DIFFERENCES={'LogEF_AccumulationOverClearance','UndershootPresence',
    'NegativeExposureMagnitude','AUC_NegativePositive_Ratio_Fixed','EBF_AccumulationDominance'}


def train_extension(frame):
    d=validate_animal_metrics(frame)
    if not d.ProtocolID.isin(['2.5Hz_40s','5Hz_20s',SHORT,LONG]).all():
        raise ValueError('Unexpected protocol in frozen animal database')
    out=[]
    for key,g in d.groupby(ID+['Metric','Units'],sort=True,dropna=False):
        identity=dict(zip(ID+['SourceMetric','ComponentUnits'],key))
        q=g.set_index('ProtocolID');s=q.loc[SHORT] if SHORT in q.index else None;l=q.loc[LONG] if LONG in q.index else None
        def value(r,k,default):return default if r is None else r.get(k,default)
        difference=identity['SourceMetric'] in DIFFERENCES
        sv=float(value(s,'Value',np.nan));lv=float(value(l,'Value',np.nan))
        valid=bool(value(s,'Eligible',False) and value(l,'Eligible',False))
        reason=[]
        for label,r in [('SHORT',s),('LONG',l)]:
            if r is None:reason.append(label+'_PROTOCOL_ABSENT')
            elif not r.Eligible:reason.append(label+':'+r.MissingReason)
        if valid and not difference and (sv<=0 or lv<=0):
            valid=False;reason.append('NONPOSITIVE_COMPONENT_LOG_RATIO_UNDEFINED_NO_PSEUDOCOUNT')
        delta=(lv-sv if difference else np.log(lv)-np.log(sv)) if valid else np.nan
        out.append(identity|dict(DateCode=value(s,'DateCode',value(l,'DateCode','')),
            ProtocolID='TRAIN_EXTENSION_10HZ',Metric='TrainExtension__'+identity['SourceMetric'],
            Units=identity['ComponentUnits'] if difference else 'dimensionless',
            Value=delta,Eligible=valid,MissingReason=';'.join(reason),
            Transform='LONG_MINUS_SHORT' if difference else 'LOG_LONG_OVER_SHORT',
            ComponentShortProtocol=SHORT,ComponentLongProtocol=LONG,
            ShortValue=sv,LongValue=lv,ShortEligible=value(s,'Eligible',False),LongEligible=value(l,'Eligible',False),
            ShortNTrials=int(value(s,'NTrials',0)),LongNTrials=int(value(l,'NTrials',0)),
            ShortRepeatIDs=value(s,'RepeatIDsUsed',''),LongRepeatIDs=value(l,'RepeatIDsUsed',''),
            ShortSourceProvenance=value(s,'SelectedTrialProvenance_JSON','[]'),LongSourceProvenance=value(l,'SelectedTrialProvenance_JSON','[]'),
            NTrials=int(value(s,'NTrials',0))+int(value(l,'NTrials',0)),
            NTrialsDefinition='TOTAL_COMPONENT_TECHNICAL_MEASUREMENTS_NOT_PAIRED_TRIALS',
            TechnicalPairing='NOT_ASSUMED_ACROSS_PROTOCOLS',PhysicalAdmission=False,
            ExposureConvention='UNCHANGED_ONSET_TO_OFFSET_PLUS_120S; different stimulation duration and total window',
            ProtocolFamily='TRAIN_EXTENSION_10HZ',DesignInterpretation='10Hz fixed; duration and pulse count covary; no division by three'))
    return pd.DataFrame(out)


def mixed_minus_equal(mixed,equal):
    m=validate_animal_metrics(mixed);e=validate_animal_metrics(equal)
    keys=ID+['Metric','Units']
    q=e.merge(m[keys+['Value','Eligible','NTrials','MissingReason']],on=keys,how='left',suffixes=('_Equal100','_Mixed'),validate='one_to_one')
    rows=[]
    for r in q.to_dict('records'):
        # pandas may expose a numpy Boolean after a merge, so parse required
        # known entries through the already validated value, not truthy text.
        valid=bool(r['Eligible_Equal100']) and pd.notna(r['Eligible_Mixed']) and bool(r['Eligible_Mixed'])
        rows.append({k:r[k] for k in ID}|dict(DateCode=r.get('DateCode',''),
          ProtocolID='MIXED_MINUS_EQUAL100',Metric='MixedMinusEqual100__'+r['Metric'],SourceMetric=r['Metric'],Units=r['Units'],
          Value=float(r['Value_Mixed']-r['Value_Equal100']) if valid else np.nan,
          Eligible=valid,MissingReason='' if valid else 'BOTH_MIXED_AND_COMPLETE_EQUAL100_REQUIRED',
          MixedValue=r['Value_Mixed'],Equal100Value=r['Value_Equal100'],
          NTrials=0,NTrialsDefinition='CHALLENGE_FITS_HAVE_PROTOCOL_POINTS_NOT_NEW_TECHNICAL_TRIALS',
          ProtocolFamily='MATCHED_MIXED_MINUS_EQUAL100',PhysicalAdmission=False,
          ScopeInterpretation='Paired fit difference on identical animals; technical selection within shared protocols retained'))
    return pd.DataFrame(rows)


def within_cell_contrasts(frame,bootstrap=20000,seed=20261018):
    rows=[]
    for key,g in frame.groupby(['Domain','Condition','ZT','Region','ProtocolID','Metric','Units'],sort=True):
        identity=dict(zip(['Domain','Condition','ZT','Region','ProtocolID','Metric','Units'],key))
        q=g[g.Eligible];name=identity['Condition']+'@ZT'+str(identity['ZT'])
        s=stable_seed(seed,'WITHIN_ANIMAL_PROTOCOL',*key)
        result=_contrast(identity,'WITHIN_ANIMAL_PROTOCOL',[q.Value.to_numpy(float)],[1],[name],[q.AnimalID.tolist()],
           bootstrap=bootstrap,seed=s,permutations=100000,exact_limit=100000,paired=True,
           Contrast='Within-animal contrast versus zero')
        result['AnalysisUnit']='one within-animal protocol/fit contrast per animal'
        result['PMethod']='ANIMAL_CONTRAST_SIGNFLIP_SYMMETRY_NULL; NO_TECHNICAL_PROTOCOL_PAIRING'
        rows.append(result)
    return pd.DataFrame(rows)


def infer_family(frame,name,expected_per_domain,*,within=False,bootstrap=20000,seed=20261018):
    """One predeclared BH family/domain; missing hypotheses count in denominator."""
    d=validate_animal_metrics(frame)
    contrasts,_=population_contrasts(d,bootstrap=bootstrap,seed=seed,family_kind='challenge')
    if within:contrasts=pd.concat([contrasts,within_cell_contrasts(d,bootstrap,seed)],ignore_index=True)
    families=[]
    for domain,idx in contrasts.groupby('Domain').groups.items():
        ids=list(idx)
        if len(ids)!=expected_per_domain:raise ValueError(f'Declared family size mismatch {domain}: {len(ids)} != {expected_per_domain}')
        p=contrasts.loc[ids,'PValue'];good=np.isfinite(p)
        adjusted=_adjust(p.fillna(1.),'BH_FDR')
        contrasts.loc[ids,'AdjustedP']=np.where(good,adjusted,np.nan)
        contrasts.loc[ids,'FamilySizeDeclared']=expected_per_domain
        contrasts.loc[ids,'FamilySizeEstimable']=int(good.sum())
        families.append(dict(Domain=domain,MultiplicityFamily=name,NDeclaredTests=expected_per_domain,NEstimableTests=int(good.sum()),
          AdjustmentMethod='BH_FDR',Unavailable='p=1 for adjustment only; reported raw/adjusted remain NA'))
    contrasts['MultiplicityFamily']=name;contrasts['AdjustmentMethod']='BH_FDR'
    groups,_=group_summaries(d,bootstrap=bootstrap,seed=seed,bayes_draws=0)
    # New output is a population-effect addendum, not an unqualified new-animal
    # prediction range. Frozen preferred R9 prediction interfaces stay unchanged.
    groups=groups.drop(columns=[c for c in groups if c.startswith('PI95') or c.startswith('PredictionInterval')],errors='ignore')
    for f in [d,contrasts,groups]:
        f['EvidenceTier']='DESIGN_MOTIVATED_EXPLORATORY_POST_R9_FREEZE'
        f['PhysicalAdmission']=False
    return dict(animal_metrics=d,group_summaries=groups,contrasts=contrasts,
      multiplicity_families=pd.DataFrame(families),leave_one_animal_out=leave_one_animal_out(contrasts))
