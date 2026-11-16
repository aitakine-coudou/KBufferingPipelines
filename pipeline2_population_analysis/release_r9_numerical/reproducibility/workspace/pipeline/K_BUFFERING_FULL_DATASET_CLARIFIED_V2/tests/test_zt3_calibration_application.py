from pathlib import Path
import sys,unittest,tempfile
from unittest.mock import patch
import numpy as np,pandas as pd
import test_zt3_calibration_contract as fixtures
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/'pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts'))
import calibrate_dat_from_history as cal
from kbuffer_full.calibration_contract import sha256_file

class CalibrationApplication(unittest.TestCase):
    setUp = fixtures.CalibrationContractTests.setUp
    def test_valid_contract_reaches_production_feature_calculation(self):
        self.assertTrue(hasattr(cal,'calibrate_recording'),'Global concentration block still has no per-recording application')
        cache=Path(self.tmp.name)/'wave.npz'
        t=np.arange(0.,200.,.1);raw=.02+.01*np.exp(-np.maximum(t-30,0)/10)
        np.savez(cache,time=t,raw=raw,stim_onset=30.,stim_offset=60.)
        row={**self.row,'WaveCacheNPZ':str(cache),'SourceChannelValidated':True,
             'Condition':'Control','ZT':3,'DateCode':'230926','ExtractionStatus':'SUCCESS'}
        contract={**self.contract,'WaveCacheSHA256':sha256_file(cache)}
        with patch.object(cal,'feature_row',return_value={'PrimaryUsableAutomated':True,'PeakAmplitude':1.}) as f:
            result=cal.calibrate_recording(row,contract)
        expected=4.46*np.exp(1000*(2*raw+.1)/142)-1.11
        np.testing.assert_allclose(f.call_args.args[1],expected)
        self.assertEqual(result['Domain'],'HistoricalCalibratedK_DAT')
        self.assertTrue(result['CalibrationValid'])
        self.assertEqual(result['CalibrationValidationStatus'],'VALIDATED')
    def test_unknown_channel_contract_cannot_load_wave(self):
        self.assertTrue(hasattr(cal,'calibrate_recording'))
        with patch.object(cal.np,'load',side_effect=AssertionError('must not load')):
            with self.assertRaises(ValueError):
                cal.calibrate_recording({**self.row,'SourceChannelValidated':None},self.contract)
    def test_missing_segment_protocol_schema_rejected(self):
        row=pd.Series(self.row|{'DateCode':'230926','Condition':'Control','ZT':3})
        with self.assertRaisesRegex(ValueError,'ProtocolID'):
            cal.choose_equation(pd.DataFrame(),row,pd.DataFrame([{'DateCode':'230926','Region':'VH','Protocols':'*'}]))

    def test_one_supported_recording_exports_while_another_remains_unresolved(self):
        import json
        from reconcile_sources import normalize, choose_candidates, calibration_eligible
        folder = Path(self.tmp.name)
        cache = folder / 'wave.npz'
        t = np.arange(0., 200., .1)
        np.savez(cache, time=t, raw=np.full_like(t, .02), stim_onset=30., stim_offset=60.)
        row = self.row | dict(WaveCacheNPZ=str(cache), SourceChannelValidated=True,
            Condition='Control', ZT=3, DateCode='230926', Domain='RawVoltage_DAT',
            SourceType='DAT_RAW', StrictEvokedSelected=True, ExtensionUsable=True,
            ExtractionStatus='SUCCESS')
        pd.DataFrame([row, row | {'Repeat': 2}]).to_csv(folder / 'traces.csv', index=False)
        contract = self.contract | {'WaveCacheSHA256': sha256_file(cache)}
        (folder / 'contracts.json').write_text(json.dumps([contract]))
        (folder / 'equations.csv').write_text('')
        (folder / 'segments.csv').write_text('DateCode,Region,ProtocolID\n')
        argv = ['calibrate', '--manifest', str(ROOT / 'pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/config/Cohort_Final.csv'),
                '--dat-traces', str(folder / 'traces.csv'), '--equations', str(folder / 'equations.csv'),
                '--calibration-segments', str(folder / 'segments.csv'), '--calibration-contracts',
                str(folder / 'contracts.json'), '--output', str(folder / 'out')]
        with patch.object(sys, 'argv', argv), patch.object(cal, 'feature_row',
                return_value={'PrimaryUsableAutomated': True, 'PeakAmplitude': 1.,
                              'RiseTime_25_75_s': 1., 'DecayTime_75_25_s': 2.,
                              'EF_AccumulationOverClearance': 2.}):
            self.assertEqual(cal.main(), 0)
        result = pd.read_csv(folder / 'out/calibrated_dat_trace_features.csv')
        audit = pd.read_csv(folder / 'out/calibration_application_audit.csv')
        self.assertEqual(result.Repeat.tolist(), [1])
        self.assertEqual(set(audit.Status), {'CALIBRATION_APPLIED', 'NO_CALIBRATION'})
        # This is the actual reconciliation boundary: normalize parses flags,
        # while choose_candidates assigns the common downstream Domain.
        consumed, _ = choose_candidates(normalize(result),
            ['DAT_PLUS_HISTORICAL_CALIBRATION', 'PXP_STORED_HISTORICAL_K'], 'ExactHistoricalK')
        self.assertEqual(consumed.Domain.tolist(), ['ExactHistoricalK'])
        self.assertTrue(calibration_eligible(consumed).all())
if __name__=='__main__':unittest.main(verbosity=2)
