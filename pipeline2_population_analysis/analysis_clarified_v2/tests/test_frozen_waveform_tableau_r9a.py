import importlib.util
from pathlib import Path
import unittest

import numpy as np

PATH = Path(__file__).resolve().parents[1] / 'scripts/plot_frozen_waveform_tableau_r9a.py'
spec = importlib.util.spec_from_file_location('frozen_tableau', PATH)
plot = importlib.util.module_from_spec(spec)
spec.loader.exec_module(plot)


class FrozenTableauContracts(unittest.TestCase):
    def test_only_frozen_baseline_and_onset_change_coordinates(self):
        t,y=plot.aligned_visual_trace([0,1,2],[3.5,4.2,3.9],1,3.5)
        np.testing.assert_array_equal(t,[-1,0,1])
        np.testing.assert_allclose(y,[0,.7,.4])

    def test_animal_first_prevents_repeat_count_weighting(self):
        t=np.arange(3.)
        curves=plot.animal_first_curves([('a',t,t*0),('a',t,t*0+2),('b',t,t*0+5)],t)
        np.testing.assert_array_equal(curves['a'],[1,1,1])
        np.testing.assert_array_equal(np.mean(list(curves.values()),axis=0),[3,3,3])

    def test_common_grid_is_inside_all_observed_supports(self):
        grid=plot.common_visual_grid([(np.arange(-3.,10),np.zeros(13)),
                                      (np.arange(-2.,8),np.zeros(10))])
        self.assertGreaterEqual(grid[0],-2.)
        self.assertLessEqual(grid[-1],7.)

    def test_no_extrapolated_animal_curve(self):
        with self.assertRaisesRegex(ValueError,'extrapolate'):
            plot.animal_first_curves([('a',np.arange(3.),np.arange(3.))],np.arange(-1.,3))

    def test_invalid_metadata_rejected(self):
        for baseline in [np.nan,np.inf]:
            with self.assertRaises(ValueError):
                plot.aligned_visual_trace([0,1],[1,2],0,baseline)

    def test_display_offset_uses_existing_prestimulus_window_only(self):
        t=np.arange(0,80,.1);y=np.full_like(t,3.5);y[t>=30]=100.
        offset,start,end=plot.source_display_offset(t,y,30.)
        self.assertEqual((offset,start,end),(3.5,10.,29.))


if __name__=='__main__':
    unittest.main()
