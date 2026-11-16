import importlib.util
from pathlib import Path
import unittest
import numpy as np
import pandas as pd

P=Path(__file__).resolve().parents[1]/'scripts/audit_unified_report_completeness_repair.py'
s=importlib.util.spec_from_file_location('report_audit',P);p=importlib.util.module_from_spec(s);s.loader.exec_module(p)


class IndependentReportContracts(unittest.TestCase):
    def point(self):
        return dict(ExpectedInFigure=True,MeasurementEligible=True,Plotted=True,ProcessedWaveformOrExportExists=True,
                    ValueAvailable=True,Value=.5,CI95Low=np.nan,CI95High=np.nan,CIPlotted=False,OmissionCategory='',ExactReason='')
    def test_finite_point_without_ci_must_remain_visible(self):
        p.scalar_contract(pd.DataFrame([self.point()]))
        r=self.point();r.update(Plotted=False,OmissionCategory='INSUFFICIENT_REFERENCE_UNCERTAINTY',ExactReason='n=1')
        with self.assertRaisesRegex(AssertionError,'Supported expected finite scalar omitted'):p.scalar_contract(pd.DataFrame([r]))
    def test_wrong_pooled_trial_weighting_is_detected(self):
        animal={'a':np.array([1.,1.]),'b':np.array([5.,5.])}
        p.assert_equal_animal_center(animal,np.array([3.,3.]))
        pooled=np.mean([[0.,0.],[2.,2.],[5.,5.]],axis=0)
        with self.assertRaisesRegex(AssertionError,'equally weighted'):p.assert_equal_animal_center(animal,pooled)
    def test_qc_failure_is_not_cache_missing(self):
        r=self.point();r.update(Value=np.nan,ValueAvailable=False,MeasurementEligible=False,Plotted=False,
                               OmissionCategory='CACHE_OR_EXPORT_MISSING',ExactReason='invalid decay envelope')
        with self.assertRaisesRegex(AssertionError,'conflated'):p.scalar_contract(pd.DataFrame([r]))
        r['OmissionCategory']='METRIC_QC_FAILED';p.scalar_contract(pd.DataFrame([r]))
    def test_na_scalar_export_record_is_not_a_finite_value(self):
        r=self.point();r.update(Value=np.nan,ValueAvailable=False,MeasurementEligible=False,Plotted=False,
                               OmissionCategory='SOURCE_STATE_UNRESOLVED',ExactReason='Smooth60 unresolved')
        p.scalar_contract(pd.DataFrame([r]))
        r['ValueAvailable']=True
        with self.assertRaisesRegex(AssertionError,'ValueAvailable'):p.scalar_contract(pd.DataFrame([r]))
    def test_main_is_historical_and_contains_processed_tableau(self):
        d=pd.DataFrame([dict(FigureID='processed_tableau_HistoricalAppliedK',Domain='HistoricalAppliedK',Placement='MAIN')])
        p.check_main_domain(d)
        d.loc[0,'Domain']='VoltagePXP'
        with self.assertRaisesRegex(AssertionError,'Voltage'):p.check_main_domain(d)


if __name__=='__main__':unittest.main()
