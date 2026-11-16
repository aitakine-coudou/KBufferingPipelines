import importlib.util
from pathlib import Path
import unittest
import tempfile
import numpy as np

PATH=Path(__file__).resolve().parents[1]/'scripts/plot_historical_core_report_repair.py'
spec=importlib.util.spec_from_file_location('core_report',PATH);p=importlib.util.module_from_spec(spec);spec.loader.exec_module(p)


class CoreReportContracts(unittest.TestCase):
    def test_all_23_frozen_metric_slots_have_exactly_one_core_panel(self):
        metrics=[m for panel in p.PANELS for m,_ in panel]
        self.assertEqual(len(metrics),23);self.assertEqual(len(set(metrics)),23)
        for metric in ['T1e_Direct_s','T50_Direct_s','TauDecay_s','ReturnDelayFromPeak_s','UndershootPresence']:
            self.assertIn(metric,metrics)

    def test_omission_categories_are_scientifically_distinct(self):
        examples=[('NO_CURRENT_SOURCE_FEATURE_ROW','PeakAmplitude','SOURCE_STATE_UNRESOLVED'),
                  ('INVALID_DECAY_LANDMARKS','EF_AccumulationOverClearance','METRIC_QC_FAILED'),
                  ('NOT_DETECTED','UndershootMagnitude','UNDERSHOOT_NOT_DETECTED'),
                  ('UNKNOWN_UNDERSHOOT_OBSERVATION','UndershootPresence','METRIC_QC_FAILED'),
                  ('LOAD_OUTSIDE_TRAINING_SUPPORT','score','REFERENCE_LOAD_OUT_OF_SUPPORT'),
                  ('FEWER_THAN_3_PROTOCOLS','score','INSUFFICIENT_VALID_PROTOCOLS'),
                  ('CACHE_OR_EXPORT_MISSING','score','CACHE_OR_EXPORT_MISSING')]
        for reason,metric,expected in examples:self.assertEqual(p.omission_category(reason,metric),expected)

    def test_point_only_and_low_refit_are_never_supported_intervals(self):
        self.assertTrue(p.interval_state(1,np.nan,np.nan).startswith('POINT_ONLY'))
        self.assertEqual(p.interval_state(1,0,2,.1),'CONDITIONAL_LOW_VALID_REFIT')
        self.assertEqual(p.interval_state(1,0,2,np.nan),'CONDITIONAL_LOW_VALID_REFIT')
        self.assertEqual(p.interval_state(1,0,2,.9),'CONDITIONAL_SUPPORTED_REFITS')

    def test_ledger_separates_source_export_eligibility_and_plot_scope(self):
        with tempfile.TemporaryDirectory() as temp:
            o=p.Output(Path(temp)/'output','HistoricalAppliedK')
            r={'AnimalID':'a','Region':'VH','Metric':'PeakAmplitude'}
            o.source_exists[('a','VH')]=True
            q=o.record('f','p',r,eligible=False,value=np.nan,reason='SOURCE_NOT_VERIFIED')
            self.assertTrue(q['SourceExists']);self.assertFalse(q['MeasurementEligible'])
            self.assertFalse(q['ProcessedWaveformOrExportExists']);self.assertFalse(q['Plotted'])
            self.assertEqual(q['OmissionCategory'],'SOURCE_STATE_UNRESOLVED')
            q=o.record('f','p',r,eligible=True,scope=False,value=1,reason='NOT_SELECTED_FOR_THIS_FIGURE')
            self.assertTrue(q['MeasurementEligible']);self.assertFalse(q['ExpectedInFigure'])
            self.assertEqual(q['OmissionCategory'],'NOT_SELECTED_FOR_THIS_FIGURE')


if __name__=='__main__':unittest.main()
