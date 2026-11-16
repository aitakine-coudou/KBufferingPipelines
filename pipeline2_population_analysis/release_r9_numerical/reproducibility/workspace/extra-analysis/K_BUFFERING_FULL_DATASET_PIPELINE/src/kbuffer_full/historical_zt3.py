"""Nonphysical historical-domain source decisions and existing metric QC.

hKU denotes the recorded transformation's numerical output, not validated mM.
This module does not alter equations, thresholds, statistics or source records.
"""
from __future__ import annotations
import numpy as np
import pandas as pd
from .ingress import strict_bool
from .metric_eligibility import metric_eligibility
INVARIANT={'RiseTime_25_75_s','DecayTime_75_25_s','EF_AccumulationOverClearance',
 'LogEF_AccumulationOverClearance','T1e_Direct_s','TauDecay_s','PositiveExposurePerPeak_s',
 'UndershootPresence','UndershootPerPeak'}
EVIDENCE=['HistoricalTransformationReproduced','DerivedTransformationVerified','SourceIdentityVerified',
          'PhysicalCalibrationValidated','CalibrationValid']


def source_repair_polynomial(voltage, *, source_identity_verified):
 if strict_bool(source_identity_verified,field='SourceIdentityVerified') is not True:
  raise ValueError('Correct source identity required before source repair')
 v=np.asarray(voltage,float)
 if v.ndim!=1 or not np.isfinite(v).all():raise ValueError('Finite voltage waveform required')
 return 3.5+3.8*v+63.6*v*v


def historical_metric_eligibility(trace, *, policy='ADJUDICATED', allowed_zts=(3,)):
 if policy not in {'ADJUDICATED','AS_RECORDED_EDIT_SENSITIVITY','EXCLUDE_EDITED_TRIALS'}:raise ValueError('Unknown historical policy')
 d=trace.copy()
 # Public historical tables use hKU quantity names; normalize only inside the
 # unchanged metric-rule evaluator, without relabelling data as voltage.
 for c in list(d):
  if '_hKU' in c:
   old=c.replace('_hKU_per_s','_sensorV_per_s').replace('_hKU_s','_sensorVs').replace('_hKU','_sensorV')
   d[old]=d[c]
 for field in EVIDENCE:
  if field not in d:raise ValueError('Missing historical evidence '+field)
  d[field]=[strict_bool(x,field=field) for x in d[field]]
 if d.PhysicalCalibrationValidated.any() or d.CalibrationValid.any():raise ValueError('Historical output is not physical calibration certification')
 for field in ['CalibrationValidated','PhysicalAdmission']:
  if field in d and any(strict_bool(v,field=field,optional=True) is True for v in d[field]):
   raise ValueError('Historical output cannot assert '+field)
 supported=(d.HistoricalTransformationReproduced|d.DerivedTransformationVerified)&d.SourceIdentityVerified
 # This source flag describes only the nonphysical historical source contract.
 d['SourceVerified']=supported
 e=metric_eligibility(d,analysis_domain='HistoricalAppliedK',allowed_zts=allowed_zts)
 keys=['Condition','ZT','DateCode','AnimalID','Region','ProtocolID','Repeat','Domain']
 meta=d[keys+EVIDENCE+['SourceDecision']].copy()
 meta['PrefactorInvarianceVerified']=[strict_bool(v,field='PrefactorInvarianceVerified',optional=True) for v in d.get('PrefactorInvarianceVerified',pd.Series(False,index=d.index))]
 e=e.merge(meta,on=keys,validate='many_to_one');e['MetricQCPassed']=e.Eligible
 edited=e.SourceDecision.isin(['250127_DH_PREFACTOR_UNRESOLVED','250127_VH_DOUBLE_DIVISION_UNRESOLVED'])
 block=pd.Series(False,index=e.index)
 if policy=='ADJUDICATED':
  block=e.SourceDecision.eq('250127_VH_DOUBLE_DIVISION_UNRESOLVED')|(
    e.SourceDecision.eq('250127_DH_PREFACTOR_UNRESOLVED')&~(e.Metric.isin(INVARIANT)&e.PrefactorInvarianceVerified.eq(True).fillna(False)))
 elif policy=='EXCLUDE_EDITED_TRIALS':block=edited
 e.loc[block,'Eligible']=False;e.loc[block,'EligibilityStatus']='INELIGIBLE_SOURCE_EDIT_UNRESOLVED';e.loc[block,'Reason']='UNRESOLVED_RECORDED_EDIT_'+policy
 e['PhysicalAdmission']=False;e['HistoricalEligibilityPolicy']=policy
 return e
