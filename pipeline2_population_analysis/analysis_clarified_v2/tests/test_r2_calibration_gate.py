"""No raw recordings: ambiguous algebra/transfer must never manufacture mM."""
import importlib.util
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch
import pandas as pd
ROOT = Path(__file__).resolve().parents[3]
SCRIPTS = ROOT / 'pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts'
sys.path.insert(0, str(SCRIPTS))
import calibrate_dat_from_history as cal
import extract_calibration_provenance as prov

class CalibrationGate(unittest.TestCase):
    def test_cal03_extra_exponential_algebra_is_not_dropped(self):
        self.assertIsNone(prov.parse_expression('4.46*exp(2*VH_10Hz10_1_K/0.288)-1.11'))
        self.assertIsNone(prov.parse_expression('4.46*exp((VH_10Hz10_1_K-0.2)/0.288)-1.11'))
    def test_cal03_polynomial_cannot_mix_source_waves(self):
        self.assertIsNone(prov.parse_expression('3.5+3.8*DH_10Hz30_1_K+63.6*VH_10Hz30_1_K^2'))
    def test_cal03_supported_equations_preserved(self):
        d=prov.parse_expression('32.1071*exp(VH_10Hz10_1_K/0.937823)-28.6695')
        self.assertEqual((d['A'],d['TauV'],d['C']), (32.1071,.937823,-28.6695))
        self.assertEqual(prov.parse_expression('3.5+3.8*VH_10Hz30_1_K+63.6*VH_10Hz30_1_K^2')['C2'],63.6)
    def test_cal02_conflicting_exact_history_never_selects_first(self):
        base=dict(DateCode='230925',Region='VH',ProtocolID='10Hz_30s',Repeat=1,AnimalID='Control_ZT3_230925',CalibrationModel='Polynomial2',C0=3.5,C1=3.8,C2=63.6,A=None,TauV=None,C=None)
        eq=pd.DataFrame([{**base,'Expression':'3.5+3.8*DH_10Hz30_1_K+63.6*DH_10Hz30_1_K^2'}, {**base,'Expression':'3.5+3.8*VH_10Hz30_1_K+63.6*VH_10Hz30_1_K^2'}])
        chosen,reason=cal.choose_equation(eq,pd.Series(base),pd.DataFrame())
        self.assertIsNone(chosen)
        self.assertIn('AMBIGUOUS',reason)
    def test_cal04_unverified_dat_transfer_never_loads_wave_or_exports_mm(self):
        with tempfile.TemporaryDirectory() as tmp:
            out=Path(tmp)/'out'
            row=dict(DateCode='230925',Region='VH',ProtocolID='10Hz_30s',Repeat=1,AnimalID='Control_ZT3_230925',StrictEvokedSelected=True,ExtensionUsable=True,ExtractionStatus='SUCCESS',WaveCacheNPZ='/must/not/load.npz')
            eq=pd.Series(dict(CalibrationModel='Polynomial2',C0=3.5,C1=3.8,C2=63.6))
            argv=['calibrate','--manifest','manifest.csv','--dat-traces','dat.csv','--equations','missing.csv','--calibration-segments','missing.csv','--output',str(out)]
            with patch.object(sys,'argv',argv), patch.object(cal.pd,'read_csv',side_effect=[pd.DataFrame(),pd.DataFrame([row])]), patch.object(cal,'validate_manifest',side_effect=lambda d:d), patch.object(cal,'admit_rows',side_effect=lambda d,**kw:d), patch.object(cal,'choose_equation',return_value=(eq,'EXACT_WAVE_EQUATION')), patch.object(cal.np,'load',side_effect=AssertionError('Unvalidated transfer loaded waveform')):
                self.assertEqual(cal.main(),0)
            audit=pd.read_csv(out/'calibration_application_audit.csv')
            self.assertEqual(audit.Status.tolist(),['CALIBRATION_TRANSFER_NOT_VALIDATED'])
            features=pd.read_csv(out/'calibrated_dat_trace_features.csv')
            self.assertEqual(len(features),0)
            self.assertIn('CalibrationValidationStatus',features.columns)

    def test_source_rejection_remains_in_calibration_audit(self):
        with tempfile.TemporaryDirectory() as tmp:
            out=Path(tmp)/'out'
            row=dict(AnimalID='Control_ZT3_230925',Region='VH',ProtocolID='10Hz_30s',Repeat=1,
                     ExtractionStatus='SUCCESS',StrictEvokedSelected=False,DATChannelAdmissionReason='Unverified channel')
            argv=['calibrate','--manifest','manifest.csv','--dat-traces','dat.csv','--equations','missing.csv','--calibration-segments','missing.csv','--output',str(out)]
            with patch.object(sys,'argv',argv), patch.object(cal.pd,'read_csv',side_effect=[pd.DataFrame(),pd.DataFrame([row])]), patch.object(cal,'validate_manifest',side_effect=lambda d:d), patch.object(cal,'admit_rows',side_effect=lambda d,**kw:d), patch.object(cal,'choose_equation',side_effect=AssertionError('Rejected source reached calibration')):
                self.assertEqual(cal.main(),0)
            audit=pd.read_csv(out/'calibration_application_audit.csv')
            self.assertEqual(audit.Status.tolist(),['SOURCE_NOT_ADMITTED'])
            self.assertIn('Unverified channel',audit.iloc[0].Reason)

if __name__=='__main__': unittest.main()
