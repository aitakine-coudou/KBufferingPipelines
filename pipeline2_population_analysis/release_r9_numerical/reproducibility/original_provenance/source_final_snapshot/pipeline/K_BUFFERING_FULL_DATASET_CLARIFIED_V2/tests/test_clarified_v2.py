from __future__ import annotations
import importlib.util
import tempfile
import unittest
from pathlib import Path
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]

def load(name,path):
    spec=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m

cal=load('cal',ROOT/'scripts/extract_calibration_provenance.py')
rec=load('rec',ROOT/'scripts/reconcile_sources.py')
rob=load('rob',ROOT/'scripts/analyze_robustness_non100hz.py')

class TestClarifiedV2(unittest.TestCase):
    def test_polynomial_calibration_parse(self):
        r=cal.parse_expression("3.56+4.0312*'DH_10Hz30_1_K'+85.06*(DH_10Hz30_1_K)^2")
        self.assertEqual(r['CalibrationModel'],'Polynomial2');self.assertAlmostEqual(r['C2'],85.06)

    def test_exponential_calibration_parse(self):
        r=cal.parse_expression("4.46*exp('DH_10Hz30_1_K'/0.288)-1.11")
        self.assertEqual(r['CalibrationModel'],'ExponentialStandard');self.assertAlmostEqual(r['TauV'],0.288);self.assertAlmostEqual(r['C'],-1.11)

    def test_one_trial_is_aggregated(self):
        d=pd.DataFrame([{'Condition':'Control','ZT':8,'DateCode':'240205','AnimalID':'Control_ZT8_240205','Region':'DH','ProtocolID':'10Hz_30s','ProtocolFamily':'Primary300Pulse','FrequencyHz':10.,'StimDuration_s':30.,'NominalPulses':300,'Domain':'VoltagePXP','Units':'V','Repeat':1,'ExtensionUsable':True,'StrictEvokedSelected':True,'SourceType':'DAT_RAW','SourceChannelValidated':True,'SelectedKChannel':1,'SelectedKChannelLabel':'K+','SelectedLFPChannel':0,'DATChannelAdmissionStatus':'ADMITTED','PeakAmplitude':1.,'AccumulationRate_25_75':2.,'ClearanceRate_75_25':1.,'EF_AccumulationOverClearance':2.,'LogEF_AccumulationOverClearance':np.log(2),'EBF_AccumulationDominance':1/3,'RiseTime_25_75_s':1.,'DecayTime_75_25_s':2.}])
        a=rec.aggregate(d);self.assertEqual(len(a),1);self.assertEqual(int(a.iloc[0].TechnicalRepeatCount),1);self.assertTrue(bool(a.iloc[0].SingleTrialAnimalProtocol))

    def test_robustness_three_protocols(self):
        g=pd.DataFrame({'ProtocolID':['2.5Hz_40s','5Hz_20s','10Hz_30s'],'Peak_RelativeTo2p5Hz':[1,2,4],'EF_AccumulationOverClearance':[2,2.5,4]})
        # Production entry now requires admitted animal/source identity and
        # actual amplitudes; a normalized predictor alone is not source evidence.
        for name, value in dict(Condition='Control', ZT=3, DateCode='230926',
                                AnimalID='Control_ZT3_230926', Region='DH',
                                Domain='VoltagePXP', Units='V', ExtensionUsable=True,
                                SelectedSourceTypes='PXP_RAW_FALLBACK').items():
            g[name] = value
        g['PeakAmplitude'] = [.1, .2, .4]
        r=rob.fit(g);self.assertIsNotNone(r);self.assertEqual(r['NProtocolPoints'],3)
        self.assertAlmostEqual(r['RobustnessAbsSlope'], .5, places=12)

    def test_100hz_not_primary(self):
        self.assertNotIn('100Hz_1s',rob.PRIMARY);self.assertEqual(len(rob.PRIMARY),4)

    def test_final_ledger_counts(self):
        d=pd.read_csv(ROOT/'config/Cohort_Final.csv',dtype={'DateCode':str});counts=d[d.Include].groupby(['Condition','ZT']).size().to_dict()
        self.assertEqual(counts,{('Control',3):7,('Control',8):8,('Control',15):6,('Epileptic',3):6,('Epileptic',8):8,('Epileptic',15):10})
        self.assertFalse(bool(d[(d.Condition=='Control')&(d.ZT==3)&(d.DateCode=='250401')].iloc[0].Include))

if __name__=='__main__':unittest.main()
