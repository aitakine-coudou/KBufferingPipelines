"""Synthetic historical-domain contracts; no physical calibration admission."""
import unittest
from pathlib import Path
import sys
import numpy as np,pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src'))
from kbuffer_full.metric_eligibility import metric_eligibility
from kbuffer_full.ingress import admit_rows
from kbuffer_full.challenge_slopes import fit_challenge_slopes
from test_zt3_metric_eligibility import fixture
try:
 from kbuffer_full.historical_zt3 import historical_metric_eligibility,source_repair_polynomial,INVARIANT
except ImportError:
 historical_metric_eligibility=source_repair_polynomial=INVARIANT=None


def historical(**kw):
 d=fixture(Domain='HistoricalAppliedK',Units='hKU',HistoricalTransformationReproduced=True,
           DerivedTransformationVerified=False,SourceIdentityVerified=True,PhysicalCalibrationValidated=False,
           CalibrationValid=False,SourceDecision='VALID_R6_STORED',PrefactorInvarianceVerified=True,StrictEvokedSelected=True,ExtensionUsable=True)
 for k,v in kw.items():d[k]=v
 return d


class HistoricalContracts(unittest.TestCase):
 def test_explicit_nonphysical_domain_permits_supported_metrics(self):
  self.assertIsNotNone(historical_metric_eligibility)
  e=historical_metric_eligibility(historical());self.assertTrue(e.Eligible.all());self.assertEqual(e.loc[e.Metric.eq('PeakAmplitude'),'Units'].iloc[0],'hKU');self.assertFalse(e.PhysicalCalibrationValidated.any())
 def test_default_voltage_admission_stays_voltage_only(self):
  with self.assertRaises(ValueError):metric_eligibility(historical())
 def test_physical_true_or_mM_relabel_never_admitted(self):
  for kw in [dict(PhysicalCalibrationValidated=True),dict(CalibrationValid=True),dict(CalibrationValidated=True),dict(PhysicalAdmission=True),dict(Units='mM')]:
   with self.assertRaises(ValueError):historical_metric_eligibility(historical(**kw))
 def test_missing_or_malformed_historical_evidence_rejected(self):
  for k in ['HistoricalTransformationReproduced','DerivedTransformationVerified','SourceIdentityVerified','PhysicalCalibrationValidated']:
   for v in ['maybe',pd.NA]:
    with self.subTest(field=k,value=str(v)):
     with self.assertRaises(ValueError):historical_metric_eligibility(historical(**{k:v}))
 def test_authorized_derived_wave_does_not_claim_historical_reproduction(self):
  e=historical_metric_eligibility(historical(HistoricalTransformationReproduced=False,DerivedTransformationVerified=True,SourceDecision='AUTHORIZED_SOURCE_REPAIR'))
  self.assertTrue(e.Eligible.all());self.assertFalse(e.HistoricalTransformationReproduced.any())
 def test_failed_source_identity_retains_values_but_rejects_all_metrics(self):
  e=historical_metric_eligibility(historical(SourceIdentityVerified=False,StrictEvokedSelected=False,ExtensionUsable=False));self.assertFalse(e.Eligible.any());self.assertEqual(e[e.Metric.eq('PeakAmplitude')].Value.iloc[0],2.)
 def test_unknown_transform_never_becomes_eligible(self):
  e=historical_metric_eligibility(historical(HistoricalTransformationReproduced=False));self.assertFalse(e.Eligible.any())
 def test_prefactor_uncertainty_is_metric_specific(self):
  e=historical_metric_eligibility(historical(SourceDecision='250127_DH_PREFACTOR_UNRESOLVED')) .set_index('Metric')
  self.assertTrue(e.loc['EF_AccumulationOverClearance','Eligible']);self.assertTrue(e.loc['TauDecay_s','Eligible']);self.assertFalse(e.loc['PeakAmplitude','Eligible']);self.assertFalse(e.loc['PositiveExposure','Eligible'])
 def test_repeated_division_does_not_pass_historical_primary(self):
  e=historical_metric_eligibility(historical(SourceDecision='250127_VH_DOUBLE_DIVISION_UNRESOLVED'));self.assertFalse(e.Eligible.any())
 def test_edit_sensitivity_is_explicit_not_silent_normalization(self):
  e=historical_metric_eligibility(historical(SourceDecision='250127_VH_DOUBLE_DIVISION_UNRESOLVED'),policy='AS_RECORDED_EDIT_SENSITIVITY');self.assertTrue(e.Eligible.all());self.assertFalse(e.PhysicalCalibrationValidated.any())
 def test_corrected_polynomial_uses_repeat2_in_both_terms(self):
  self.assertIsNotNone(source_repair_polynomial);v=np.array([0.,.1,.2]);got=source_repair_polynomial(v,source_identity_verified=True);np.testing.assert_allclose(got,3.5+3.8*v+63.6*v*v)
  with self.assertRaises(ValueError):source_repair_polynomial(v,source_identity_verified=False)
 def test_historical_ingress_requires_explicit_nonphysical_evidence(self):
  d=admit_rows(historical(),kind='trace');self.assertEqual(d.Domain.iloc[0],'HistoricalAppliedK')
  with self.assertRaises(ValueError):admit_rows(historical(PhysicalCalibrationValidated=True),kind='trace')
 def test_historical_slopes_do_not_set_physical_flags_true(self):
  rows=[]
  for i,p in enumerate(['2.5Hz_40s','5Hz_20s','10Hz_10s','10Hz_30s'],1):
   r=historical().iloc[0].to_dict();r.update(ProtocolID=p,PeakAmplitude=float(i),ClearanceRate_75_25=float(i)**2,AccumulationRate_25_75=float(i),EF_AccumulationOverClearance=float(i),SourceType='PXP_HISTORICAL_APPLIED',SourceScaleID='TEST_COMMON_HISTORICAL_SCALE',HistoricalTransformationSupported=True);rows.append(r)
  s=fit_challenge_slopes(pd.DataFrame(rows));self.assertTrue(s.FitStatus.eq('ESTIMATED').all());self.assertAlmostEqual(s[s.Model.eq('ClearanceAmplitude')].SignedSlope.iloc[0],2.)
 def test_one_trial_aggregation_and_duplicate_guard(self):
  from kbuffer_full.scoped_zt3 import aggregate_metrics
  e=historical_metric_eligibility(historical());a=aggregate_metrics(e);self.assertTrue(a.NEligibleTrials.eq(1).all())
  with self.assertRaisesRegex(ValueError,'Duplicate'):aggregate_metrics(pd.concat([e,e]))
 def test_public_hKU_quantity_names_preserve_existing_QC(self):
  d=historical().rename(columns=lambda c:c.replace('_sensorV_per_s','_hKU_per_s').replace('_sensorV','_hKU'))
  self.assertTrue(historical_metric_eligibility(d).Eligible.all())
 def test_shared_historical_rule_cannot_bypass_source_identity(self):
  e=metric_eligibility(historical(SourceIdentityVerified=False),analysis_domain='HistoricalAppliedK');self.assertFalse(e.Eligible.any())
 def test_prefactor_invariance_requires_actual_evidence(self):
  e=historical_metric_eligibility(historical(SourceDecision='250127_DH_PREFACTOR_UNRESOLVED',PrefactorInvarianceVerified=False));self.assertFalse(e.Eligible.any())
 def test_voltage_optimizer_invariance_is_not_assumed_from_positive_scaling(self):
  sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
  from analyze_historical_zt3_r7 import voltage_eligibility
  from kbuffer_full.ingress import authority
  rows=[]
  for a in authority().query('FinalPrimaryInclude and ZT == 3').itertuples():
   for region in a.ExpectedRegions.split(';'):
    rows.append(fixture(Condition=a.Condition,DateCode=a.DateCode,AnimalID=a.AnimalID,Region=region,StrictEvokedSelected=True,ExtensionUsable=True,SourceDecision='250127_VH_DOUBLE_DIVISION_UNRESOLVED',VoltageScaleInvariantMetrics='EF_AccumulationOverClearance;RiseTime_25_75_s'))
  e=voltage_eligibility(pd.concat(rows,ignore_index=True));e=e[e.AnimalID.eq('Epileptic_ZT3_250127')&e.Region.eq('VH')].set_index('Metric')
  self.assertTrue(e.loc['EF_AccumulationOverClearance','Eligible']);self.assertFalse(e.loc['TauDecay_s','Eligible']);self.assertFalse(e.loc['PeakAmplitude','Eligible'])
 def test_mixed_voltage_sources_require_verified_common_coordinate(self):
  rows=[]
  for i,p in enumerate(['2.5Hz_40s','5Hz_20s','10Hz_10s','10Hz_30s'],1):
   x=fixture().iloc[0].to_dict();x.update(ProtocolID=p,PeakAmplitude=float(i),ClearanceRate_75_25=float(i*i),AccumulationRate_25_75=float(i),EF_AccumulationOverClearance=float(i),ExtensionUsable=True,SourceType='DAT_RAW' if i==1 else 'PXP_RAW_FALLBACK',SourceScaleID='VERIFIED_COMMON_COORDINATE',SourceChannelValidated=True);rows.append(x)
  d=pd.DataFrame(rows);self.assertFalse(fit_challenge_slopes(d).FitStatus.eq('ESTIMATED').any())
  d['CommonVoltageCoordinateVerified']=True;self.assertTrue(fit_challenge_slopes(d).FitStatus.eq('ESTIMATED').all())
  d.loc[0,'SourceScaleID']='OTHER_GAIN';self.assertFalse(fit_challenge_slopes(d).FitStatus.eq('ESTIMATED').any())

if __name__=='__main__':unittest.main()
