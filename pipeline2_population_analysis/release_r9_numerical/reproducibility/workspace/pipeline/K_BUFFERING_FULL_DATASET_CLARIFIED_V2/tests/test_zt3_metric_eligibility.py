"""Metric-specific eligibility contracts; synthetic metadata, no recordings."""
import unittest
import numpy as np
import pandas as pd

from kbuffer_full.metric_eligibility import metric_eligibility


def fixture(**updates):
    row = dict(Condition="Control", ZT=3, DateCode="230926", AnimalID="Control_ZT3_230926",
               Region="VH", ProtocolID="10Hz_30s", Repeat=1, Domain="VoltagePXP", Units="V",
               SourceVerified=True, ExtractionStatus="SUCCESS", ManualQCAction="",
               RawSNR=20., AutomatedQCFlags="", PeakAmplitude=2., PeakTime_s=60.,
               StimOnset_s=30., StimOffset_s=60., SamplingHz=100., TraceStart_s=0., TraceEnd_s=300.,
               RiseLowTime_25_75_s=40., RiseHighTime_25_75_s=50., RiseTime_25_75_s=10.,
               DecayHighTime_25_75_s=65., DecayLowTime_25_75_s=85., DecayTime_75_25_s=20.,
               AccumulationRate_25_75=.1, ClearanceRate_75_25=.05,
               EF_AccumulationOverClearance=2., LogEF_AccumulationOverClearance=np.log(2.),
               T1e_Direct_s=15., T1eCrossingObserved=True,
               TauDecay_s=12., TauFit_R2=.95, TauFitStart_s=62., TauFitEnd_s=95.,
               TauFitConverged=True, TauFitNPoints=3301,
               BaselineValue_sensorV=.1, BaselineSlope_sensorV_per_s=.0001,
               BaselineDriftCorrected=False, AUC_UnresolvedNegativeEndFlag=False,
               K_AUC_FixedStart_s=30., K_AUC_FixedEnd_s=180., PositiveExposure=30.,
               PositiveExposurePerPeak_s=15., ReturnToBaseline_s=100.,
               UndershootPresent=True, UndershootThreshold_sensorV=.06,
               UndershootMagnitude=.2, UndershootPerPeak=.1, NadirTime_s=130.)
    row.update(updates)
    return pd.DataFrame([row])


class MetricEligibilityContracts(unittest.TestCase):
    def result(self, **updates):
        return metric_eligibility(fixture(**updates)).set_index("Metric")

    def test_complete_evidence_accepts_each_metric(self):
        r = self.result()
        self.assertTrue(r.Eligible.all())
        self.assertEqual(r.loc["UndershootPresence", "EligibilityStatus"], "DETECTED")

    def test_bad_tau_and_auc_do_not_erase_core(self):
        r = self.result(TauFit_R2=.79, AUC_UnresolvedNegativeEndFlag=True,
                        AutomatedQCFlags="TAU_POOR_FIT;AUC_UNRESOLVED_NEGATIVE_END")
        self.assertTrue(r.loc["EF_AccumulationOverClearance", "Eligible"])
        self.assertFalse(r.loc["TauDecay_s", "Eligible"])
        self.assertFalse(r.loc["PositiveExposure", "Eligible"])

    def test_decay_failure_keeps_peak_and_rise_not_ef(self):
        r = self.result(DecayLowTime_25_75_s=np.nan, DecayTime_75_25_s=np.nan,
                        ClearanceRate_75_25=np.nan, EF_AccumulationOverClearance=np.nan,
                        AutomatedQCFlags="PRIMARY_THRESHOLD_FAILURE", PrimaryUsableAutomated=False)
        self.assertTrue(r.loc["PeakAmplitude", "Eligible"])
        self.assertTrue(r.loc["RiseTime_25_75_s", "Eligible"])
        self.assertFalse(r.loc["EF_AccumulationOverClearance", "Eligible"])
        self.assertTrue(r.loc["T1e_Direct_s", "Eligible"])

    def test_t1e_requires_observed_crossing_even_when_finite(self):
        r = self.result(T1eCrossingObserved=pd.NA)
        self.assertFalse(r.loc["T1e_Direct_s", "Eligible"])
        self.assertEqual(r.loc["T1e_Direct_s", "EligibilityStatus"], "UNKNOWN")

    def test_tau_requires_convergence_and_existing_minimum_fit_points(self):
        for updates in ({"TauFitConverged": False}, {"TauFitNPoints": 7}, {"TauFitEnd_s": 61.}):
            self.assertFalse(self.result(**updates).loc["TauDecay_s", "Eligible"])
        r = self.result(TauFitConverged=pd.NA)
        self.assertEqual(r.loc["TauDecay_s", "EligibilityStatus"], "UNKNOWN")

    def test_tau_r2_threshold_is_existing_point_eight_inclusive(self):
        self.assertTrue(self.result(TauFit_R2=.8).loc["TauDecay_s", "Eligible"])
        self.assertFalse(self.result(TauFit_R2=np.nan).loc["TauDecay_s", "Eligible"])

    def test_incomplete_auc_window_rejects_but_preserves_value(self):
        r = self.result(K_AUC_FixedEnd_s=179., TraceEnd_s=179.)
        self.assertFalse(r.loc["PositiveExposure", "Eligible"])
        self.assertEqual(r.loc["PositiveExposure", "Value"], 30.)
        self.assertIn("INCOMPLETE", r.loc["PositiveExposure", "Reason"])

    def test_missing_drift_evidence_is_unknown_not_pass(self):
        r = self.result(AUC_UnresolvedNegativeEndFlag=pd.NA)
        self.assertEqual(r.loc["PositiveExposure", "EligibilityStatus"], "UNKNOWN")

    def test_not_detected_undershoot_is_observed_presence_but_not_zero_magnitude(self):
        r = self.result(UndershootPresent=False, UndershootMagnitude=np.nan,
                        UndershootPerPeak=np.nan, NadirTime_s=np.nan)
        self.assertTrue(r.loc["UndershootPresence", "Eligible"])
        self.assertEqual(r.loc["UndershootPresence", "EligibilityStatus"], "NOT_DETECTED")
        self.assertFalse(r.loc["UndershootMagnitude", "Eligible"])
        self.assertTrue(pd.isna(r.loc["UndershootMagnitude", "Value"]))

    def test_absence_without_observed_return_or_window_is_unknown(self):
        r = self.result(UndershootPresent=False, ReturnToBaseline_s=np.nan)
        self.assertFalse(r.loc["UndershootPresence", "Eligible"])
        self.assertEqual(r.loc["UndershootPresence", "EligibilityStatus"], "UNKNOWN")

    def test_source_failure_low_snr_and_manual_exclusion_block_every_metric(self):
        for updates in ({"SourceVerified": pd.NA}, {"SourceVerified": False},
                        {"RawSNR": 4.99}, {"ExtractionStatus": "FAILED"},
                        {"ManualQCAction": "EXCLUDE"}, {"ManualQCAction": "EXCLUDE_TRIAL"}):
            self.assertFalse(self.result(**updates).Eligible.any())

    def test_optional_boolean_strings_strict_and_unknown_preserved(self):
        self.assertFalse(self.result(TauFitConverged="false").loc["TauDecay_s", "Eligible"])
        with self.assertRaisesRegex(ValueError, "TauFitConverged"):
            self.result(TauFitConverged="maybe")

    def test_duplicate_trace_keys_and_other_zt_rejected(self):
        with self.assertRaisesRegex(ValueError, "duplicate"):
            metric_eligibility(pd.concat([fixture(), fixture()]))
        with self.assertRaisesRegex(ValueError, "ZT3"):
            metric_eligibility(fixture(ZT=8))

    def test_input_unchanged_and_incompatible_mM_label_rejected(self):
        df = fixture(); before = df.copy(deep=True)
        metric_eligibility(df); pd.testing.assert_frame_equal(df, before)
        with self.assertRaisesRegex(ValueError, "Units"):
            metric_eligibility(fixture(Units="mM"))


if __name__ == "__main__": unittest.main(verbosity=2)
