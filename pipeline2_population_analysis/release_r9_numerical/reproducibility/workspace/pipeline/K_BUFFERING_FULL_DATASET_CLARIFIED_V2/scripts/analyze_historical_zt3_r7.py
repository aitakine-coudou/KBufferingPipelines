#!/usr/bin/env python3
"""Scoped nonphysical ZT3 analysis; retains the established animal estimators.

The numerical historical unit hKU is never a physical mM admission. Source
repair, waveform transformation, metric selection and aggregation are exported
separately. No raw recording is read by this analysis stage.
"""
from pathlib import Path
import argparse,sys,json,hashlib
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[3];BASE=ROOT/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE';sys.path.insert(0,str(BASE/'src'))
from kbuffer_full.historical_zt3 import historical_metric_eligibility,INVARIANT
from kbuffer_full.metric_eligibility import metric_eligibility,METRICS,KEYS
from kbuffer_full.scoped_zt3 import validate_scope,aggregate_metrics,GROUP
from kbuffer_full.challenge_slopes import fit_challenge_slopes,MODELS
from kbuffer_full.ingress import strict_bool
from kbuffer_full import statistics as stats
TRIAL=[k for k in KEYS if k!='Domain'];PAIRKEY=TRIAL+['Metric'];PROTO=[k for k in GROUP if k!='Domain']


def read(path):return pd.read_csv(path,dtype={'DateCode':str})
def affirm(values):return pd.Series([strict_bool(v,field='evidence',optional=True) for v in values],index=values.index,dtype='boolean').eq(True).fillna(False)


def voltage_eligibility(v,policy='ADJUDICATED'):
 e=metric_eligibility(validate_scope(v));e['MetricQCPassed']=e.Eligible
 meta=v[KEYS+['SourceDecision','VoltageScaleInvariantMetrics']];e=e.merge(meta,on=KEYS,validate='many_to_one')
 affected=e.SourceDecision.eq('250127_VH_DOUBLE_DIVISION_UNRESOLVED')
 invariant=pd.Series([m in str(s).split(';') for m,s in zip(e.Metric,e.VoltageScaleInvariantMetrics)],index=e.index)
 block=affected&~invariant if policy=='ADJUDICATED' else affected if policy=='EXCLUDE_EDITED_TRIALS' else pd.Series(False,index=e.index)
 e.loc[block,'Eligible']=False;e.loc[block,'Reason']='UNRESOLVED_RECORDED_DOUBLE_DIVISION_VOLTAGE_SCALE';e.loc[block,'EligibilityStatus']='INELIGIBLE_SOURCE_EDIT_UNRESOLVED'
 e['PhysicalCalibrationValidated']=False;e['PhysicalAdmission']=False;e['HistoricalEligibilityPolicy']=policy
 return e


def model_protocols(e,trace):
 rows=[]
 for model,(x,y) in MODELS.items():
  variables=list(dict.fromkeys([x,y]));q=e[e.Metric.isin(variables)];joint=q.groupby(KEYS).Eligible.all().rename('ModelTrialEligible').reset_index();q=q.merge(joint,on=KEYS,validate='many_to_one');q['Eligible']=q.ModelTrialEligible
  a=aggregate_metrics(q);wide=a.pivot(index=GROUP,columns='Metric',values='Value').reset_index()
  detail=a.groupby(GROUP,dropna=False).agg(NEligibleTrials=('NEligibleTrials','min'),RepeatIDsUsed=('RepeatIDsUsed','first')).reset_index();wide=wide.merge(detail,on=GROUP,validate='one_to_one');wide['ExtensionUsable']=wide.NEligibleTrials.gt(0);wide['StrictEvokedSelected']=wide.ExtensionUsable
  meta=trace[GROUP+['Units','SourceScaleID','PhysicalCalibrationValidated','CalibrationValid']].drop_duplicates();wide=wide.merge(meta,on=GROUP,validate='one_to_one')
  for _,r in wide.iterrows():
   sel=trace.copy()
   for k in GROUP:sel=sel[sel[k].eq(r[k])]
   reps={int(x) for x in str(r.RepeatIDsUsed).split(';') if x};sel=sel[sel.Repeat.isin(reps)]
   sources=sorted(set(sel.SourceType.dropna()));record=r.to_dict();record.update(Model=model,SelectedSourceTypes=';'.join(sources),SourceChannelValidated=bool(len(sel) and affirm(sel.get('SourceChannelValidated',pd.Series(True,index=sel.index))).all()),CommonVoltageCoordinateVerified=bool(len(sel) and affirm(sel.get('CommonVoltageCoordinateVerified',pd.Series(False,index=sel.index))).all()),SourceIdentityVerified=bool(len(sel)),HistoricalTransformationSupported=bool(len(sel)))
   rows.append(record)
 return pd.DataFrame(rows)


def fit_models(e,trace):
 p=model_protocols(e,trace);ss=[]
 for model,g in p.groupby('Model'):
  q=fit_challenge_slopes(g.drop(columns='Model'));ss.append(q[q.Model.eq(model)])
 return p,pd.concat(ss,ignore_index=True)


def aggregate_case(e,trace,out,case):
 out.mkdir(exist_ok=False);a=aggregate_metrics(e);mp,slopes=fit_models(e,trace)
 e.to_csv(out/'per_trial_metric_eligibility.csv',index=False);a.to_csv(out/'animal_protocol_metrics.csv',index=False);mp.to_csv(out/'model_joint_trial_protocols.csv',index=False);slopes.to_csv(out/'challenge_fits.csv',index=False)
 n=a.groupby(['Condition','Region','ProtocolID','Metric','Units'],dropna=False).agg(NAvailableAnimals=('AnimalID','nunique'),NEligibleAnimals=('Value',lambda x:int(np.isfinite(x).sum())),NEligibleTrials=('NEligibleTrials','sum')).reset_index();n.to_csv(out/'actual_metric_sample_sizes.csv',index=False)
 return a,slopes,n


def run(args):
 out=args.output;out.mkdir(exist_ok=False);h=validate_scope(read(args.input/'historical_trial_features.csv'));v=validate_scope(read(args.input/'voltage_trial_features.csv'));assert len(h)==len(v)==200
 # Header identity and documented transfer, not physical calibration.
 v['SourceChannelValidated']=True;v['CommonVoltageCoordinateVerified']=True
 # Retain a scale-invariant endpoint only after this actual affected waveform
 # demonstrates invariance; optimizer-scale sensitivity is not silently waived.
 affected=v.AnimalID.eq('Epileptic_ZT3_250127')&v.Region.eq('VH')&v.ProtocolID.eq('10Hz_10s')&v.Repeat.eq(2)
 actual=v[affected].iloc[0];alternative=read(args.input/'250127_single_division_voltage_sensitivity.csv').iloc[0];checks=[];passed=[]
 for metric in sorted(INVARIANT):
  field='UndershootPresent' if metric=='UndershootPresence' else metric
  a=actual[field];b=alternative[field]
  same=(pd.isna(a) and pd.isna(b)) or (pd.notna(a) and pd.notna(b) and np.isclose(float(a),float(b),rtol=1e-5,atol=1e-7))
  checks.append(dict(Metric=metric,OriginalValue=a,SingleDivisionSensitivityValue=b,InvarianceVerified=bool(same),AdmissionCorrection=False))
  if same:passed.append(metric)
 pd.DataFrame(checks).to_csv(out/'250127_voltage_scale_invariance.csv',index=False)
 v['VoltageScaleInvariantMetrics']='';v.loc[affected,'VoltageScaleInvariantMetrics']=';'.join(passed)
 eh=historical_metric_eligibility(h);ev=voltage_eligibility(v)
 cases={'historical_adjudicated':(eh,h),'voltage_adjudicated':(ev,v)}
 for policy,name in [('AS_RECORDED_EDIT_SENSITIVITY','historical_as_recorded_edits'),('EXCLUDE_EDITED_TRIALS','historical_exclude_both_edited_trials')]:cases[name]=(historical_metric_eligibility(h,policy=policy),h)
 for name,mask in [('historical_230925_DH2p5_repeat1_only',h.AnimalID.eq('Control_ZT3_230925')&h.Region.eq('DH')&h.ProtocolID.eq('2.5Hz_40s')&h.Repeat.eq(2)),('historical_without_recovered_DH10_repeat2',h.AnimalID.eq('Control_ZT3_230925')&h.Region.eq('DH')&h.ProtocolID.eq('10Hz_10s')&h.Repeat.eq(2))]:
  e=eh.copy();ids=h.loc[mask,KEYS];idx=e.merge(ids.assign(Omit=True),on=KEYS,how='left').Omit.eq(True);e.loc[idx,'Eligible']=False;e.loc[idx,'Reason']='NAMED_REPEAT1_ONLY_SENSITIVITY';cases[name]=(e,h)
 alt=read(args.input/'historical_single_division_sensitivity.csv');single=h.copy();target=single.AnimalID.eq('Epileptic_ZT3_250127')&single.Region.eq('VH')&single.ProtocolID.eq('10Hz_10s')&single.Repeat.eq(2);single= pd.concat([single[~target],alt],ignore_index=True);cases['historical_single_division_sensitivity']=(historical_metric_eligibility(single),single)
 cases['voltage_exclude_double_division_trial']=(voltage_eligibility(v,policy='EXCLUDE_EDITED_TRIALS'),v)
 results={};sample=[];allslopes=[]
 for case,(e,t) in cases.items():
  a,s,n=aggregate_case(e,t,out/case,case);results[case]=(a,s);sample.append(n.assign(Case=case));allslopes.append(s.assign(Case=case));print(json.dumps(dict(Case=case,EligibleTrialMetrics=int(e.Eligible.sum()),ProtocolsWithAnyMetric=int(a[a.NEligibleTrials.gt(0)][GROUP].drop_duplicates().shape[0]),EstimatedModels=int(s.FitStatus.eq('ESTIMATED').sum()))),flush=True)
 pd.concat(sample,ignore_index=True).to_csv(out/'all_case_sample_sizes.csv',index=False);pd.concat(allslopes,ignore_index=True).to_csv(out/'all_case_challenge_fits.csv',index=False)
 # Same-identity trial comparison. Dimensioned values remain in separate units.
 pair=ev[PAIRKEY+['Value','Units','Eligible','Reason']].merge(eh[PAIRKEY+['Value','Units','Eligible','Reason']],on=PAIRKEY,suffixes=('_Voltage','_Historical'),validate='one_to_one');pair['BothEligible']=pair.Eligible_Voltage&pair.Eligible_Historical;pair['SameUnits']=pair.Units_Voltage.eq(pair.Units_Historical);pair['HistoricalMinusVoltage']=np.where(pair.SameUnits,pair.Value_Historical-pair.Value_Voltage,np.nan);pair['HistoricalPerVoltage']=pair.Value_Historical/pair.Value_Voltage.replace(0,np.nan);pair['RatioUnits']=np.where(pair.SameUnits,'dimensionless','hKU/V');pair.to_csv(out/'matched_trial_voltage_historical_comparison.csv',index=False)
 common=pair[PAIRKEY+['BothEligible']];ehm=eh.merge(common,on=PAIRKEY,validate='one_to_one');evm=ev.merge(common,on=PAIRKEY,validate='one_to_one');ehm.Eligible=ehm.BothEligible;evm.Eligible=evm.BothEligible
 for case,e,t in [('historical_matched_trial_intersection',ehm,h),('voltage_matched_trial_intersection',evm,v)]:results[case]=aggregate_case(e,t,out/case,case)[:2]
 am=results['voltage_matched_trial_intersection'][0];bm=results['historical_matched_trial_intersection'][0];availablev=results['voltage_adjudicated'][0];availableh=results['historical_adjudicated'][0]
 comparison=am[PROTO+['Metric','Value','Units','NEligibleTrials','RepeatIDsUsed']].merge(bm[PROTO+['Metric','Value','Units','NEligibleTrials','RepeatIDsUsed']],on=PROTO+['Metric'],suffixes=('_Voltage','_Historical'),validate='one_to_one')
 for side,data in [('Voltage',availablev),('Historical',availableh)]:
  comparison=comparison.merge(data[PROTO+['Metric','Value','NEligibleTrials']].rename(columns={'Value':'AvailableCaseValue_'+side,'NEligibleTrials':'AvailableCaseNTrials_'+side}),on=PROTO+['Metric'],validate='one_to_one');comparison['SelectionEffect_'+side]=comparison['AvailableCaseValue_'+side]-comparison['Value_'+side]
 comparison['MatchedRatio_HistoricalPerVoltage']=comparison.Value_Historical/comparison.Value_Voltage.replace(0,np.nan)
 ratios=pair[pair.BothEligible].groupby(PROTO+['Metric'],dropna=False).HistoricalPerVoltage.mean().rename('ArithmeticMeanOfMatchedTrialRatios').reset_index();comparison=comparison.merge(ratios,on=PROTO+['Metric'],how='left',validate='one_to_one');comparison['AggregationRatioDifference']=comparison.MatchedRatio_HistoricalPerVoltage-comparison.ArithmeticMeanOfMatchedTrialRatios;comparison.to_csv(out/'matched_animal_protocol_decomposition.csv',index=False)
 # Transformation / input version / historical postoperations / source repairs, without biological inference on invalid stored waves.
 proc=read(args.input/'processing_stage_features.csv');rows=[]
 for metric in METRICS:
  if metric=='UndershootPresence':proc[metric]=proc.UndershootPresent.map(lambda x:float(strict_bool(x,field='UndershootPresent',optional=True)) if not pd.isna(x) else np.nan)
  wide=proc.pivot(index=TRIAL,columns='ProcessingStage',values=metric).reset_index();wide=wide.merge(h[TRIAL+[metric]] if metric!='UndershootPresence' else h[TRIAL+['UndershootPresent']].rename(columns={'UndershootPresent':metric}),on=TRIAL,validate='one_to_one').rename(columns={metric:'SelectedHistorical'})
  wide=wide.merge(v[TRIAL+[metric]] if metric!='UndershootPresence' else v[TRIAL+['UndershootPresent']].rename(columns={'UndershootPresent':metric}),on=TRIAL,validate='one_to_one').rename(columns={metric:'VoltageValue'});wide['Metric']=metric;unit=eh.loc[eh.Metric.eq(metric),'Units'].iloc[0];wide['HistoricalUnits']=unit;wide['VoltageUnits']=ev.loc[ev.Metric.eq(metric),'Units'].iloc[0]
  wide['InputVersionEffect_historicalUnits']=wide.HISTORICAL_ASSIGNMENT_PRE_POSTOPS-wide.TRANSFORM_CURRENT_VOLTAGE;wide['HistoricalPostoperationEffect_historicalUnits']=wide.ORIGINAL_STORED_AUDIT_ONLY-wide.HISTORICAL_ASSIGNMENT_PRE_POSTOPS;wide['SourceRepairEffect_historicalUnits']=wide.SelectedHistorical-wide.ORIGINAL_STORED_AUDIT_ONLY;wide['TransformOnlyRatio_historicalPerVoltage']=wide.TRANSFORM_CURRENT_VOLTAGE/pd.to_numeric(wide.VoltageValue,errors='coerce').replace(0,np.nan)
  defects=wide.AnimalID.eq('Control_ZT3_230925')&wide.Region.eq('DH')&wide.ProtocolID.isin(['10Hz_10s','2.5Hz_40s'])&wide.Repeat.eq(2)
  wide['OriginalStoredSourceIdentityVerified']=~defects
  wide.loc[defects,'HistoricalPostoperationEffect_historicalUnits']=np.nan
  wide['OriginalStoredValuesAreAuditOnly']=True;rows.append(wide)
 pd.concat(rows,ignore_index=True).to_csv(out/'waveform_processing_and_source_effects.csv',index=False)
 # Existing primary EF animal inference: main historical data only. Voltage primary results are unchanged and reused from R4.
 primary=availableh[availableh.ProtocolID.eq('10Hz_30s')&availableh.Metric.eq('EF_AccumulationOverClearance')].rename(columns={'Value':'EF_AccumulationOverClearance'});primary=primary[primary.NEligibleTrials.gt(0)]
 contrasts=stats.primary_contrasts(primary,args.bootstrap,args.seed);contrasts['Domain']='HistoricalAppliedK';contrasts['MultiplicityFamily']='FIVE_ZT3_PRIMARY_EF_CONTRASTS_HOLM';contrasts['CIConvention']='POINTWISE_ANIMAL_BOOTSTRAP_95_PERCENT_NOT_MULTIPLICITY_ADJUSTED';contrasts.to_csv(out/'primary_historical_EF_contrasts.csv',index=False)
 stats.variability_comparisons(primary,args.bootstrap,args.seed).to_csv(out/'primary_historical_EF_variability.csv',index=False);stats.leave_one_animal_out(primary).to_csv(out/'primary_historical_EF_leave_one_animal_out.csv',index=False)
 descriptives=[];tests=[]
 for metric,g in availableh[availableh.ProtocolID.eq('10Hz_30s')].groupby('Metric'):
  q=g.rename(columns={'Value':metric});s=stats.summarize_metric_by_group(q,metric,args.bootstrap,args.seed+len(descriptives));s['Units']=g.Units.iloc[0];descriptives.append(s)
  test=stats.pairwise_metric_condition_tests(q,[metric],args.bootstrap,args.seed+len(tests));test['Units']=g.Units.iloc[0];test['InferenceStatus']='EXPLORATORY_BH_WITHIN_TWO_REGIONS_PER_METRIC_NOT_GLOBAL_FAMILY';tests.append(test)
 pd.concat(descriptives,ignore_index=True).to_csv(out/'primary_historical_metric_descriptives.csv',index=False);pd.concat(tests,ignore_index=True).to_csv(out/'primary_historical_metric_condition_contrasts.csv',index=False)
 summaries=[];stests=[]
 for model,g in results['historical_adjudicated'][1].groupby('Model'):
  for value in (['SignedSlope','RobustnessAbsSlope'] if model=='Robustness' else ['SignedSlope']):
   summaries.append(stats.summarize_metric_by_group(g,value,args.bootstrap,args.seed).assign(Model=model));stests.append(stats.pairwise_metric_condition_tests(g,[value],args.bootstrap,args.seed).assign(Model=model,InferenceStatus='EXPLORATORY_BH_WITHIN_TWO_REGIONS_PER_METRIC_NOT_GLOBAL_FAMILY'))
 pd.concat(summaries,ignore_index=True).to_csv(out/'historical_challenge_group_summaries.csv',index=False);pd.concat(stests,ignore_index=True).to_csv(out/'historical_challenge_condition_contrasts.csv',index=False)
 status=dict(Scope='13_INCLUDED_ZT3_ANIMALS_ONLY',HistoricalUnits='hKU_NOT_VALIDATED_mM',PhysicalAdmission=False,Full45AnimalGO=False,BootstrapReplicates=args.bootstrap,Seed=args.seed,BiologicalUnit='ANIMAL',TechnicalAggregation='GEOMETRIC_EF_ARITHMETIC_OTHERS_ONE_VALID_TRIAL',PrimaryHistoricalN=primary.groupby(['Condition','Region']).AnimalID.nunique().to_dict().__str__(),VoltagePrimaryStatistics='REUSE_R4_UNCHANGED_10Hz30_INPUTS',SourceRepairs='230925_GENUINE_DH10Hz10r2_AND_DH2p5r2_BOTH_INPUT_TERMS',UnchangedVoltageStatisticsRerun=False)
 (out/'STATUS.json').write_text(json.dumps(status,indent=2));print(contrasts[['Contrast','EF_Ratio','ExactP','HolmP']].to_string(index=False));print(json.dumps(status,indent=2))


if __name__=='__main__':
 ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);ap.add_argument('--bootstrap',type=int,default=20000);ap.add_argument('--seed',type=int,default=20261016);run(ap.parse_args())
