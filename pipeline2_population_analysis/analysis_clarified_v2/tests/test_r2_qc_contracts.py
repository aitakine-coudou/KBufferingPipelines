"""Synthetic metadata/feature contracts; no raw source reads or statistical fits."""
from contextlib import redirect_stdout
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
import reconcile_sources as rec
import final_preflight as pre
from kbuffer_full.ingress import authority


def row(animal='Control_ZT3_230926', domain='VoltagePXP', protocol='10Hz_30s', **kw):
    condition, zt, date = animal.split('_')
    frequency, duration = protocol.split('_')
    r = dict(Condition=condition, ZT=int(zt[2:]), DateCode=date, AnimalID=animal,
             Domain=domain, Region='DH', ProtocolID=protocol, Repeat=1,
             ProtocolFamily='Primary300Pulse' if protocol == '10Hz_30s' else 'EqualPulse100',
             FrequencyHz=float(frequency[:-2]), StimDuration_s=float(duration[:-1]), NominalPulses=300 if protocol == '10Hz_30s' else 100,
             Units='V' if domain == 'VoltagePXP' else 'mM', SourceType='DAT_RAW' if domain == 'VoltagePXP' else 'PXP_STORED_HISTORICAL_K',
             ExtractionStatus='SUCCESS', StrictEvokedSelected=True, ExtensionUsable=True,
             PeakAmplitude=2., RiseTime_25_75_s=1., DecayTime_75_25_s=2.,
             EF_AccumulationOverClearance=2., LogEF_AccumulationOverClearance=np.log(2),
             CalibrationValid=True if domain == 'ExactHistoricalK' else pd.NA,
             CalibrationValidationStatus='VALIDATED' if domain == 'ExactHistoricalK' else 'NOT_APPLICABLE',
             SmoothingStabilityPassed=True, SmoothingPeakRelativeDifference=.01,
             SmoothingAbsDeltaLogEF=.01, SmoothingRiseRelativeDifference=.01,
             SmoothingDecayRelativeDifference=.01)
    r.update(kw)
    if r['SourceType'] in {'DAT_RAW','DAT_PLUS_HISTORICAL_CALIBRATION'} and 'SourceChannelValidated' not in kw:
        # Positive fixtures represent the producer's explicit unique K+ channel
        # mapping, distinct from unknown/failed channel fixtures below.
        r.update(SourceChannelValidated=True,SelectedKChannel=1,SelectedKChannelLabel='K+',
                 SelectedLFPChannel=0,DATChannelAdmissionStatus='ADMITTED',
                 DATChannelAdmissionReason='Synthetic unique explicit K+ label, V/s, matches selected channel')
    return r


def full_fixture():
    m = pd.read_csv(ROOT / 'config/Cohort_Final.csv', dtype={'DateCode': str})
    # These fields are produced by manifest application, not changed scientific policy.
    m['PXPSelectionStatus'] = 'UNIQUE'; m['PXPOverride'] = ''
    rows = [row(a.AnimalID, domain, protocol, Region=region)
            for _, a in authority().query('FinalPrimaryInclude').iterrows()
            for region in a.ExpectedRegions.split(';')
            for domain in rec.DOMAINS.values()
            for protocol in ['5Hz_20s', '10Hz_10s', '10Hz_30s']]
    return m, pd.DataFrame(rows)


def execute_preflight(m, tr, protocol=None, cov=None):
    pr = rec.aggregate(tr) if protocol is None else protocol
    cv = rec.coverage(pr, m) if cov is None else cov
    with tempfile.TemporaryDirectory() as td:
        p = Path(td); (p/'rec').mkdir()
        m.to_csv(p/'manifest.csv', index=False)
        tr.to_csv(p/'rec/all_trace_features.csv', index=False)
        pr.to_csv(p/'rec/all_protocol_features.csv', index=False)
        cv.to_csv(p/'rec/protocol_coverage_and_robustness_eligibility.csv', index=False)
        with patch.object(sys, 'argv', ['preflight', '--manifest', str(p/'manifest.csv'), '--reconciled', str(p/'rec'), '--output', str(p/'out')]), redirect_stdout(io.StringIO()):
            result = pre.main()
        return result, pd.read_csv(p/'out/FINAL_PREFLIGHT_CHECKS.csv'), json.loads((p/'out/FINAL_PREFLIGHT_STATUS.json').read_text())


class SourceQCContracts(unittest.TestCase):
    def test_dat_channel_validation_is_required_without_changing_valid_ranks(self):
        fallback=row(SourceType='PXP_RAW_FALLBACK')
        for flag,expected in [(pd.NA,'PXP_RAW_FALLBACK'),(False,'PXP_RAW_FALLBACK'),(True,'DAT_RAW')]:
            with self.subTest(flag=flag):
                dat=row(SourceType='DAT_RAW',SourceChannelValidated=flag,SelectedKChannel=1,
                        SelectedKChannelLabel='K+',SelectedLFPChannel=0,
                        DATChannelAdmissionStatus='ADMITTED' if flag is True else 'REJECTED_UNVERIFIED_CHANNEL')
                selected,_=rec.choose_candidates(pd.DataFrame([dat,fallback]),['DAT_RAW','PXP_RAW_FALLBACK'],'VoltagePXP')
                self.assertEqual(selected.iloc[0].SourceType,expected)
                normalized=rec.normalize(pd.DataFrame([dat,fallback]))
                self.assertTrue(pd.isna(normalized.iloc[1].SourceChannelValidated))
        for flag in ['truthy',2]:
            with self.subTest(flag=flag),self.assertRaisesRegex(ValueError,'SourceChannelValidated'):
                rec.choose_candidates(pd.DataFrame([row(SourceType='DAT_RAW',SourceChannelValidated=flag)]),['DAT_RAW'],'VoltagePXP')

    def test_dat_calibration_cannot_bypass_unknown_channel(self):
        dat=row(domain='HistoricalCalibratedK_DAT',SourceType='DAT_PLUS_HISTORICAL_CALIBRATION',CalibrationValid=True,CalibrationValidationStatus='VALIDATED',SourceChannelValidated=pd.NA)
        stored=row(domain='ExactHistoricalK',SourceType='PXP_STORED_HISTORICAL_K')
        selected,_=rec.choose_candidates(pd.DataFrame([dat,stored]),['DAT_PLUS_HISTORICAL_CALIBRATION','PXP_STORED_HISTORICAL_K'],'ExactHistoricalK')
        self.assertEqual(selected.iloc[0].SourceType,'PXP_STORED_HISTORICAL_K')

    def test_src_calibration_unknown_cannot_outrank_valid_stored(self):
        a = row(domain='ExactHistoricalK', SourceType='DAT_PLUS_HISTORICAL_CALIBRATION', CalibrationValid=pd.NA, CalibrationValidationStatus='UNKNOWN')
        b = row(domain='ExactHistoricalK')
        chosen, audit = rec.choose_candidates(pd.DataFrame([a,b]), ['DAT_PLUS_HISTORICAL_CALIBRATION','PXP_STORED_HISTORICAL_K'], 'ExactHistoricalK')
        self.assertEqual(chosen.iloc[0].SourceType, 'PXP_STORED_HISTORICAL_K')
        self.assertTrue(chosen.iloc[0].CandidateUsable)

    def test_src_equation_alone_never_certifies_concentration(self):
        a = row(domain='ExactHistoricalK', CalibrationValid=pd.NA, CalibrationValidationStatus='EQUATION_PRESENT', CalibrationExpression='3.5+V')
        chosen, audit = rec.choose_candidates(pd.DataFrame([a]), ['PXP_STORED_HISTORICAL_K'], 'ExactHistoricalK')
        self.assertFalse(chosen.iloc[0].ExtensionUsable)
        self.assertFalse(chosen.iloc[0].CandidateUsable)
        self.assertEqual(chosen.iloc[0].SourceSelectionStatus, 'NO_USABLE_CANDIDATE')
        self.assertTrue(rec.aggregate(chosen).empty)

    def test_unvalidated_concentration_is_audit_only_and_empty_calibration_is_no_go(self):
        m,_=full_fixture()
        unknown=row(domain='ExactHistoricalK', CalibrationValid=pd.NA, CalibrationValidationStatus='UNKNOWN', PeakAmplitude=7.3)
        failed=row(Repeat=2, ExtractionStatus='FAILED', StrictEvokedSelected=False, ExtensionUsable=False, PeakAmplitude=np.nan)
        with tempfile.TemporaryDirectory() as td:
            p=Path(td);(p/'pxp').mkdir()
            m.to_csv(p/'manifest.csv',index=False)
            pd.DataFrame([row(),failed,unknown]).to_csv(p/'pxp/all_trace_features.csv',index=False)
            with patch.object(sys,'argv',['reconcile','--manifest',str(p/'manifest.csv'),'--pxp-extracted',str(p/'pxp'),'--dat-traces',str(p/'absent_dat.csv'),'--calibrated-dat-traces',str(p/'absent_cal.csv'),'--output',str(p/'out')]),redirect_stdout(io.StringIO()):
                rec.main()
            selected=pd.read_csv(p/'out/all_trace_features.csv')
            self.assertEqual(set(selected.Domain),{'VoltagePXP'})
            self.assertEqual(len(selected),2)
            self.assertEqual(len(selected.query("ExtractionStatus == 'FAILED'")),1)
            audit=pd.read_csv(p/'out/unvalidated_concentration_candidate_audit.csv')
            self.assertEqual(len(audit),1)
            self.assertEqual(audit.iloc[0].Units,'UNVALIDATED')
            self.assertEqual(audit.iloc[0].ReportedUnits,'mM')
            self.assertEqual(audit.iloc[0].ReportedDomain,'ExactHistoricalK')
            self.assertEqual(audit.iloc[0].PeakAmplitude,7.3)
            self.assertFalse(audit.ExtensionUsable.any())
            self.assertTrue(pd.read_csv(p/'out/HistoricalCalibratedK_Reconciled_trace_features.csv').empty)
            self.assertTrue(pd.read_csv(p/'out/HistoricalCalibratedK_Reconciled_protocol_features.csv').empty)
            with patch.object(sys,'argv',['preflight','--manifest',str(p/'manifest.csv'),'--reconciled',str(p/'out'),'--output',str(p/'pre')]),redirect_stdout(io.StringIO()):
                self.assertEqual(pre.main(),2)
            status=json.loads((p/'pre/FINAL_PREFLIGHT_STATUS.json').read_text())
            self.assertEqual(status['Status'],'NO_GO')
            self.assertIn('PRIMARY_10HZ30_COVERAGE',status['AutomatedFailures'])

    def test_unvalidated_preferred_candidate_audited_when_valid_fallback_wins(self):
        m,_=full_fixture()
        with tempfile.TemporaryDirectory() as td:
            p=Path(td);(p/'pxp').mkdir()
            m.to_csv(p/'manifest.csv',index=False)
            pd.DataFrame([row(),row(domain='ExactHistoricalK',PeakAmplitude=6.2)]).to_csv(p/'pxp/all_trace_features.csv',index=False)
            pd.DataFrame([row(domain='HistoricalCalibratedK_DAT',CalibrationValid=pd.NA,CalibrationValidationStatus='UNKNOWN',PeakAmplitude=9.3)]).to_csv(p/'cal.csv',index=False)
            with patch.object(sys,'argv',['reconcile','--manifest',str(p/'manifest.csv'),'--pxp-extracted',str(p/'pxp'),'--dat-traces',str(p/'absent.csv'),'--calibrated-dat-traces',str(p/'cal.csv'),'--output',str(p/'out')]),redirect_stdout(io.StringIO()):
                rec.main()
            selected=pd.read_csv(p/'out/HistoricalCalibratedK_Reconciled_trace_features.csv')
            self.assertEqual(selected.iloc[0].SourceType,'PXP_STORED_HISTORICAL_K')
            self.assertEqual(selected.iloc[0].Units,'mM')
            self.assertEqual(selected.iloc[0].PeakAmplitude,6.2)
            audit=pd.read_csv(p/'out/unvalidated_concentration_candidate_audit.csv')
            self.assertEqual(audit.iloc[0].SourceType,'DAT_PLUS_HISTORICAL_CALIBRATION')
            self.assertEqual(audit.iloc[0].PeakAmplitude,9.3)
            self.assertEqual(audit.iloc[0].Units,'UNVALIDATED')

    def test_qc01_failed_trial_does_not_increase_repeat_count(self):
        tr = pd.DataFrame([row(), row(Repeat=2, ExtractionStatus='FAILED', ExtensionUsable=False, StrictEvokedSelected=False, PeakAmplitude=np.nan)])
        self.assertEqual(int(rec.aggregate(tr).iloc[0].TechnicalRepeatCount),1)

    def test_qc06_three_valid_protocols_no_2p5_requirement(self):
        m,tr=full_fixture()
        result, checks, status=execute_preflight(m,tr)
        self.assertEqual(result,0,checks.loc[~checks.Passed].to_dict('records'))
        self.assertNotIn('250424_CALIBRATED_2.5Hz_40s',set(checks.Code))
        cv=rec.coverage(rec.aggregate(tr),m)
        self.assertEqual(len(cv),176)
        self.assertTrue(cv.RobustnessEligible.all())
        self.assertFalse(cv.SlopeEstimable.any())
        self.assertTrue(cv.SlopeStatus.eq('NOT_ESTIMABLE_MISSING_2P5_NORMALIZER').all())

    def test_slope_diagnostic_matches_existing_three_protocol_two_load_rule(self):
        m,_=full_fixture()
        protocols=['2.5Hz_40s','5Hz_20s','10Hz_30s']
        for peaks,expected in [([1.,1.,2.],True),([1.,1.,1.],False)]:
            with self.subTest(peaks=peaks):
                tr=pd.DataFrame([row(protocol=protocol,PeakAmplitude=peak) for protocol,peak in zip(protocols,peaks)])
                cv=rec.coverage(rec.aggregate(tr),m)
                q=cv[(cv.AnimalID=='Control_ZT3_230926') & (cv.Region=='DH') & (cv.Domain=='VoltagePXP')].iloc[0]
                self.assertEqual(q.NPrimaryProtocols,3)
                self.assertTrue(q.RobustnessEligible)
                self.assertEqual(bool(q.SlopeEstimable),expected)

    def test_qc06_present_but_invalid_protocol_not_coverage(self):
        m,tr=full_fixture()
        pr=rec.aggregate(tr)
        ix=(pr.AnimalID=='Epileptic_ZT15_250424') & (pr.Region=='VH') & (pr.Domain=='ExactHistoricalK') & (pr.ProtocolID=='5Hz_20s')
        pr.loc[ix,'ExtensionUsable']=False
        cv=rec.coverage(pr,m)
        q=cv[(cv.AnimalID=='Epileptic_ZT15_250424') & (cv.Region=='VH') & (cv.Domain=='ExactHistoricalK')].iloc[0]
        self.assertEqual(q.NPrimaryProtocols,2)
        self.assertFalse(q.RobustnessEligible)

    def test_qc03_noise_instability_is_warning_not_measurement_rescue(self):
        m,tr=full_fixture()
        tr.loc[tr.DateCode=='230925','SmoothingStabilityPassed']=False
        result,checks,status=execute_preflight(m,tr)
        self.assertEqual(result,0)
        self.assertEqual(checks.set_index('Code').loc['SMOOTHING_STABILITY','Status'],'WARNING')
        tr.loc[(tr.DateCode=='230925') & (tr.Region=='VH') & (tr.ProtocolID=='10Hz_30s'),'RiseTime_25_75_s']=np.nan
        result,checks,status=execute_preflight(m,tr)
        self.assertEqual(result,2)
        self.assertIn('PRIMARY_10HZ30_COVERAGE',status['AutomatedFailures'])

    def test_qc04_missing_and_nonfinite_sensitivity_never_pass(self):
        m,tr=full_fixture()
        for name, value in [('SmoothingStabilityPassed',pd.NA), ('SmoothingRiseRelativeDifference',np.nan)]:
            with self.subTest(name=name):
                bad=tr.copy();bad[name]=bad[name].astype(object);bad.loc[bad.DateCode=='230925',name]=value
                result,checks,status=execute_preflight(m,bad)
                self.assertEqual(result,2)
                self.assertIn('SMOOTHING_EVIDENCE',status['AutomatedFailures'])

    def test_int03_omitted_or_forged_coverage_rejected(self):
        m,tr=full_fixture();pr=rec.aggregate(tr);cv=rec.coverage(pr,m)
        result,checks,status=execute_preflight(m,tr,pr,cv.iloc[1:])
        self.assertEqual(result,2)
        self.assertIn('COVERAGE_RECOMPUTED',status['AutomatedFailures'])
        # Keep the forged coverage complete while deleting required trace evidence.
        tr=tr[~((tr.AnimalID=='Control_ZT3_230925') & (tr.Region=='VH') & (tr.ProtocolID=='10Hz_30s'))]
        result,checks,status=execute_preflight(m,tr,pr,cv)
        self.assertEqual(result,2)
        self.assertIn('PROTOCOL_TRACE_CONSISTENCY',status['AutomatedFailures'])
        self.assertIn('PRIMARY_10HZ30_COVERAGE',status['AutomatedFailures'])

    def test_int04_unknown_calibration_cannot_yield_go(self):
        m,tr=full_fixture();tr.loc[tr.Domain=='ExactHistoricalK','CalibrationValid']=pd.NA
        result,checks,status=execute_preflight(m,tr)
        self.assertEqual(result,2)
        self.assertIn('CALIBRATION_VALIDITY',status['AutomatedFailures'])

    def test_src01_preflight_accepts_authoritative_final_despite_stale_scan_ambiguity(self):
        m,tr=full_fixture()
        m.loc[m.AnimalID=='Control_ZT8_240213','PXPSelectionStatus']='AMBIGUOUS_MULTIPLE_PXP'
        result,checks,status=execute_preflight(m,tr)
        self.assertEqual(result,0,checks.loc[~checks.Passed].to_dict('records'))

    def test_qc11_known_absent_region_rejected(self):
        m,tr=full_fixture();pr=rec.aggregate(tr)
        bad=pd.DataFrame([dict(pr.iloc[0],Condition='Epileptic',ZT=3,DateCode='240516',AnimalID='Epileptic_ZT3_240516',Region='DH')])
        with self.assertRaisesRegex(ValueError,'region'):
            rec.coverage(pd.concat([pr,bad],ignore_index=True),m)


if __name__=='__main__': unittest.main(verbosity=2)
