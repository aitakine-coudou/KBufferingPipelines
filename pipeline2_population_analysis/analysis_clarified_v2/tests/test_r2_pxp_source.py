"""Actual numerical runtime, synthetic waveforms and temporary metadata only."""
from pathlib import Path
from types import SimpleNamespace
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src'))
from kbuffer_full import pipeline as engine
from kbuffer_full.ingress import admit_rows, authority
from kbuffer_full.protocols import WaveKey

class ReachedReader(Exception): pass

class PXPSourceContracts(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup)
        self.root=Path(self.tmp.name)

    def manifest(self,animal='Control_ZT8_240213'):
        r=authority().set_index('AnimalID').loc[animal].to_dict()
        return r | {'AnimalID':animal,'Include':True,'RelativeFolder':r['SourceFolderRelative'],
                    'FinalPXP':r['AuthoritativePXPFilename'],'PXPOverride':'','SelectedPXP':'stale.pxp',
                    'PXPSelectionStatus':'AMBIGUOUS_MULTIPLE_PXP'}

    def source_files(self,row):
        folder=self.root/row['RelativeFolder'];folder.mkdir(parents=True,exist_ok=True)
        for name in [row['AuthoritativePXPFilename'],'stale.pxp']:
            (folder/name).write_text('SYNTHETIC METADATA PLACEHOLDER - NOT A RECORDING')
        return folder

    def opened(self,row):
        with patch.object(engine,'read_pxp_selected',side_effect=ReachedReader) as reader:
            with self.assertRaises(ReachedReader):
                engine.extract_animal(self.root,row,self.root/'out',{},[],force=True)
        return reader.call_args.args[0]

    def test_src01_final_pxp_beats_stale_selected_and_scan_ambiguity(self):
        r=self.manifest();f=self.source_files(r)
        self.assertEqual(self.opened(r),f/r['FinalPXP'])

    def test_src02_conflicting_override_and_final_rejected(self):
        for field in ['PXPOverride','FinalPXP']:
            r=self.manifest();self.source_files(r);r[field]='stale.pxp'
            with self.subTest(field=field), patch.object(engine,'read_pxp_selected',side_effect=AssertionError('reader forbidden')):
                with self.assertRaisesRegex(ValueError,'authoritative|conflict'):
                    engine.extract_animal(self.root,r,self.root/'out',{},[],force=True)

    def test_src02_missing_approved_file_never_falls_back(self):
        r=self.manifest();f=self.source_files(r);(f/r['FinalPXP']).unlink()
        with patch.object(engine,'read_pxp_selected',side_effect=AssertionError('reader forbidden')):
            with self.assertRaises(FileNotFoundError):
                engine.extract_animal(self.root,r,self.root/'out',{},[],force=True)

    def test_src02_nullable_final_requires_authorized_fallback(self):
        r=self.manifest();f=self.source_files(r)
        r.update(FinalPXP=pd.NA,SelectedPXP=r['AuthoritativePXPFilename'],PXPSelectionStatus='UNIQUE')
        self.assertEqual(self.opened(r),f/r['AuthoritativePXPFilename'])
        r['SelectedPXP']='stale.pxp'
        with self.assertRaises(ValueError):self.opened(r)

    def test_src01_filename_alias_250402_keeps_authoritative_file(self):
        r=self.manifest('Epileptic_ZT15_250402');f=self.source_files(r)
        self.assertEqual(self.opened(r).name,'250401_ZT15_Pilo_Experiment.pxp')

    def test_pxp_sensitivity_real_engine_preserves_failed_rows_and_domains(self):
        r=self.manifest('Control_ZT3_230925');self.source_files(r)
        r.update(SelectedPXP=r['FinalPXP'],PXPSelectionStatus='UNIQUE',DefaultStimOnset_s=30.)
        t=np.arange(0.,180.,.05)
        excursion=np.where(t<30.,0.,np.where(t<60.,1.-np.exp(-(t-30.)/4.),(1.-np.exp(-30./4.))*np.exp(-(t-60.)/9.)))
        waves={}
        for domain, y in [('VoltagePXP',.1*excursion),('ExactHistoricalK',3.5+excursion)]:
            for repeat, times, values in [(1,t,y),(2,np.array([0.,1.]),np.array([0.,0.]))]:
                key=WaveKey(domain,'VH','10Hz_30s',repeat)
                waves[key]=SimpleNamespace(data=values,x_values=lambda times=times:times,full_path=f'root:{domain}_{repeat}')
        with patch.object(engine,'read_pxp_selected',return_value=(waves,{},'',[])):
            result=engine.extract_animal(self.root,r,self.root/'out',{},[],force=True)
        tr=pd.read_csv(result['TrialCSV'],dtype={'DateCode':str})
        admitted=admit_rows(tr)
        good=admitted[admitted.Repeat==1];bad=admitted[admitted.Repeat==2]
        self.assertEqual(len(good),2);self.assertTrue(good.ExtractionStatus.eq('SUCCESS').all())
        self.assertTrue(good.SmoothingEvidenceStatus.isin(['STABLE','UNSTABLE']).all())
        self.assertTrue(good.SmoothingStabilityPassed.notna().all())
        for name in ['SmoothingPeakRelativeDifference','SmoothingAbsDeltaLogEF','SmoothingRiseRelativeDifference','SmoothingDecayRelativeDifference']:
            self.assertTrue(np.isfinite(good[name]).all(),name)
        self.assertTrue(bad.ExtractionStatus.eq('FAILED').all())
        self.assertFalse(bad.ExtensionUsable.any())
        self.assertTrue(bad.SmoothingStabilityPassed.isna().all())
        self.assertTrue(admitted.loc[admitted.Domain=='ExactHistoricalK','CalibrationValid'].isna().all())
        self.assertTrue(admitted.loc[admitted.Domain=='ExactHistoricalK','CalibrationValidationStatus'].eq('UNKNOWN').all())

if __name__=='__main__':unittest.main(verbosity=2)
