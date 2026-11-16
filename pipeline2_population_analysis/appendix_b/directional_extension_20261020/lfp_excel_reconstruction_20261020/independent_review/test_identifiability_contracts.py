"""Synthetic examples establishing limits of scalar inversion, not historical fits."""
import json
from pathlib import Path
import unittest
import numpy as np

class IdentifiabilityContracts(unittest.TestCase):
 def test_distinct_spike_boundaries_reproduce_entire_transformed_pulse(self):
  # Flat onset/return samples are fixed points of reflection about the onset value.
  # Four distinct boundary pairs give the same exact waveform, extrema and area.
  v=np.array([0.,0.,.3,.6,.6,-1.,.2,.6,.6,0.,0.])
  outputs=[];bounds=[]
  for a in [3,4]:
   for b in [7,8]:
    z=v.copy();z[a:b+1]=2*v[a]-v[a:b+1]
    outputs.append(z);bounds.append((a,b))
  for out in outputs[1:]:np.testing.assert_array_equal(out,outputs[0])
  self.assertEqual(len(set(bounds)),4)
  self.assertEqual(len(set(float(np.trapezoid(x,dx=.001)) for x in outputs)),1)
  self.assertEqual(float(v.min()),-1.)
  self.assertEqual(float(v.max()),.6)

 def test_matching_amplitudes_does_not_determine_integration(self):
  a=np.array([0.,.6,0.,-1.,0.]);b=np.array([0.,.6,.6,-1.,0.])
  self.assertEqual(a.min(),b.min());self.assertEqual(a.max(),b.max())
  self.assertNotEqual(float(np.trapezoid(a,dx=.001)),float(np.trapezoid(b,dx=.001)))

 def test_per_pulse_integrals_sum_without_second_integration(self):
  integrals=np.array([1.,2.,4.])*1e-6
  self.assertAlmostEqual(float(integrals.sum()),7e-6)
  self.assertNotEqual(float(np.trapezoid(integrals)),float(integrals.sum()))
  self.assertNotEqual(float(np.trapezoid(integrals,dx=.1)),float(integrals.sum()))

 def test_whole_trace_absolute_area_is_not_onset_pivot_reflection(self):
  v=np.array([.6,.6,-1.,.2,.6]);reflected=2*v[0]-v
  self.assertNotEqual(float(np.trapezoid(np.abs(v),dx=.001)),float(np.trapezoid(reflected,dx=.001)))

if __name__=='__main__':
 suite=unittest.defaultTestLoader.loadTestsFromTestCase(IdentifiabilityContracts)
 run=unittest.TextTestRunner(verbosity=2).run(suite)
 report={'TestsRun':run.testsRun,'Failures':len(run.failures),'Errors':len(run.errors),'Passed':run.wasSuccessful(),'Scope':'SYNTHETIC_NONIDENTIFIABILITY_AND_DIMENSIONAL_CONTRACTS_NOT_HISTORICAL_ALGORITHM_IDENTIFICATION'}
 (Path(__file__).resolve().parent/'identifiability_contracts.json').write_text(json.dumps(report,indent=2)+'\n')
 raise SystemExit(not run.wasSuccessful())
