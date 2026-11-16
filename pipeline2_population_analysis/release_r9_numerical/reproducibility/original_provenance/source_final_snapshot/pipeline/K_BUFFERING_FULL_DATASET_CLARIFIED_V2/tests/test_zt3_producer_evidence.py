from pathlib import Path
import sys,unittest
from unittest.mock import patch
import numpy as np
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src'))
from kbuffer_full import local_trace as engine
from kbuffer_full.pipeline import feature_row

class ProducerEvidence(unittest.TestCase):
    def test_optimizer_status_is_recorded_without_changing_fit(self):
        t=np.arange(0.,60.,.1);y=2*np.exp(-t/8.)
        cfg=engine.PipelineConfig(root_dir='.')
        real=engine.least_squares
        def failed(*a,**kw):
            r=real(*a,**kw);r.success=False;r.status=0
            return r
        with patch.object(engine,'least_squares',side_effect=failed):
            f=engine.fit_monoexponential_decay(t,y,0,2.,cfg)
        self.assertIn('TauFitConverged',f)
        self.assertFalse(f['TauFitConverged'])
        self.assertGreater(f['TauFitNPoints'],8)
        self.assertAlmostEqual(f['TauDecay_s'],8.,places=4)
    def test_too_short_fit_does_not_claim_convergence(self):
        f=engine.fit_monoexponential_decay(np.arange(4.),np.ones(4),0,1.,
                                          engine.PipelineConfig(root_dir='.'))
        self.assertFalse(f.get('TauFitConverged',True))
        self.assertLess(f['TauFitNPoints'],8)
    def test_feature_producer_records_observed_crossing_and_bounds(self):
        t=np.arange(0.,240.,.1)
        y=np.where(t<30,0.,np.where(t<60,(t-30)/30,np.exp(-(t-60)/10)))
        cfg=engine.PipelineConfig(root_dir='.')
        f=feature_row(t,y,cfg)
        self.assertIn('T1eCrossingObserved',f)
        self.assertTrue(f['T1eCrossingObserved'])
        self.assertEqual(f['TraceStart_s'],0.)
        self.assertEqual(f['TraceEnd_s'],t[-1])
if __name__=='__main__':unittest.main(verbosity=2)
