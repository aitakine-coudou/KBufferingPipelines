"""Deterministic statistical contracts with real SciPy/statsmodels/sklearn."""
from __future__ import annotations

import math
import contextlib
import io
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
BASE = ROOT / "extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE"
CLARIFIED = ROOT / "pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2"
sys.path[:0] = [str(BASE / "src"), str(CLARIFIED / "scripts")]
from kbuffer_full import pipeline, statistics as stats
import reconcile_sources as reconcile


def row(date="230926", condition="Control", region="DH", **kwargs):
    r = dict(Condition=condition, ZT=3, DateCode=date, AnimalID=f"{condition}_ZT3_{date}",
             Region=region, ProtocolID="10Hz_30s", Repeat=1, ProtocolFamily="Primary300Pulse",
             FrequencyHz=10, StimDuration_s=30, NominalPulses=300, Domain="VoltagePXP", Units="V",
             ExtractionStatus="SUCCESS", StrictEvokedSelected=True, ExtensionUsable=True,
             SourceType="PXP_RAW_FALLBACK", PeakAmplitude=4., AccumulationRate_25_75=1.,
             ClearanceRate_75_25=.25, EF_AccumulationOverClearance=4.,
             LogEF_AccumulationOverClearance=math.log(4), RiseTime_25_75_s=2., DecayTime_75_25_s=8.,
             T1e_Direct_s=10., TauDecay_s=np.nan, Peak_RelativeTo2p5Hz=2., PositiveExposure=40.,
             K_AUC_Fixed_Positive_per_Peak_s=10., UndershootPerPeak=.1, TechnicalRepeatCount=1)
    r.update(kwargs); return r


def reference_fixture():
    rows = []
    for condition, dates in [("Control", ["230925", "230926", "231002", "231003", "231010"]),
                             ("Epileptic", ["240319", "240321"])]:
        for a, date in enumerate(dates):
            for r, region in enumerate(["DH", "VH"]):
                for p, protocol in enumerate(["2.5Hz_40s", "5Hz_20s", "10Hz_10s", "10Hz_30s"]):
                    load = (1 + .2*a + .08*r) * (1 + p*.5 + a*p*.013)
                    recovery = math.exp(1 + .35*math.log(load) + .12*r + .07*p + .03*(a*a) + .01*a*r)
                    rows.append(row(date, condition, region, ProtocolID=protocol,
                                    ProtocolFamily="Primary300Pulse" if p == 3 else "EqualPulse100",
                                    Peak_RelativeTo2p5Hz=load, T1e_Direct_s=recovery,
                                    EF_AccumulationOverClearance=math.exp(.2*a+.07*r),
                                    K_AUC_Fixed_Positive_per_Peak_s=math.exp(.1*a+.03*a*a+.05*r)))
    return pd.DataFrame(rows)


class StatisticalContracts(unittest.TestCase):
    def test_MET01_actual_waveform_EF_rate_and_time_identity(self):
        with tempfile.TemporaryDirectory() as tmp:
            cfg = pipeline.make_config(Path(tmp), Path(tmp), 60., "10Hz_30s")
            time = np.arange(0., 260., .1)
            signal = np.where(time < 60., 0., np.where(time < 90., 4*(time-60)/30,
                              4*np.exp(-(time-90)/35)))
            result = pipeline.feature_row(time, signal, cfg)
            ef = result["EF_AccumulationOverClearance"]
            self.assertGreater(ef, 0)
            self.assertAlmostEqual(ef, result["AccumulationRate_25_75"] / result["ClearanceRate_75_25"], places=12)
            self.assertAlmostEqual(ef, result["DecayTime_75_25_s"] / result["RiseTime_25_75_s"], places=12)
            self.assertAlmostEqual(result["LogEF_AccumulationOverClearance"], math.log(ef), places=12)
            self.assertNotEqual(result["T1e_Direct_s"], result["TauDecay_s"])

    def test_MET02_logs_reject_invalid_and_reference_counts_finite_positive_only(self):
        for invalid in [0., -1., np.nan, np.inf, -np.inf, "invalid"]:
            self.assertTrue(math.isnan(stats.logpos(invalid)))
        result = stats.group_reference_stats([1., 4., 0., -2., np.nan, np.inf], B=20, seed=17)
        self.assertEqual(result["N"], 2); self.assertAlmostEqual(result["GeometricMean"], 2.)
        self.assertGreater(result["PI95_High"], result["GeometricMeanCI_High"])

    def test_MET03_technical_geometric_mean_one_trial_and_missing_tau(self):
        traces = pd.DataFrame([row(EF_AccumulationOverClearance=1., LogEF_AccumulationOverClearance=0.),
                               row(Repeat=2, EF_AccumulationOverClearance=9., LogEF_AccumulationOverClearance=math.log(9)),
                               row("231002", EF_AccumulationOverClearance=4.),
                               row("231002", Repeat=2, ExtractionStatus="FAILED", ExtensionUsable=False,
                                   StrictEvokedSelected=False, EF_AccumulationOverClearance=np.nan)])
        for aggregate in [pipeline.aggregate_trials, reconcile.aggregate]:
            protocol = aggregate(traces)
            self.assertEqual(len(protocol), 2)
            first = protocol[protocol.DateCode.eq("230926")].iloc[0]
            second = protocol[protocol.DateCode.eq("231002")].iloc[0]
            self.assertEqual(first.TechnicalRepeatCount, 2); self.assertAlmostEqual(first.EF_AccumulationOverClearance, 3.)
            self.assertEqual(second.TechnicalRepeatCount, 1)
            self.assertTrue(protocol.TauDecay_s.isna().all())
            self.assertEqual(stats.group_reference_stats(protocol.EF_AccumulationOverClearance, B=20)["N"], 2)

    def test_STAT01_independent_conditions_and_only_same_animal_region_pairs(self):
        data = pd.DataFrame([row("230925", region="DH", EF_AccumulationOverClearance=1.),
                             row("230925", region="VH", EF_AccumulationOverClearance=2.),
                             row("230926", region="DH", EF_AccumulationOverClearance=4.),
                             row("231002", region="VH", EF_AccumulationOverClearance=8.),
                             row("240319", "Epileptic", "DH", EF_AccumulationOverClearance=2.),
                             row("240319", "Epileptic", "VH", EF_AccumulationOverClearance=8.),
                             row("240321", "Epileptic", "DH", EF_AccumulationOverClearance=8.)])
        result = stats.primary_contrasts(data, B=20, seed=2).set_index("Contrast")
        self.assertEqual(result.loc["VH-DH within Control", "N_Paired"], 1)
        self.assertEqual(result.loc["VH-DH within Epileptic", "N_Paired"], 1)
        independent = result.loc["Epileptic-Control within DH"]
        self.assertEqual(independent.N_Control, 2); self.assertEqual(independent.N_Epileptic, 2)
        self.assertAlmostEqual(independent.EF_Ratio, 2.)
        self.assertAlmostEqual(result.loc["Condition x Region difference-in-differences", "EF_Ratio"], 2.)

    def test_STAT02_missing_region_whole_stratum_does_not_invent_pair(self):
        data = pd.DataFrame([row("230925"), row("230926"), row("240319", "Epileptic"),
                             row("240321", "Epileptic")])
        result = stats.primary_contrasts(data, B=20)
        self.assertEqual(list(result.Contrast), ["Epileptic-Control within DH"])

    def test_STAT03_metric_specific_N_does_not_use_EF_or_trial_count(self):
        data = pd.DataFrame([row("230925", Metric=np.nan), row("230926", Metric=2., TechnicalRepeatCount=6),
                             row("231002", Metric=4., TechnicalRepeatCount=1)])
        result = stats.summarize_metric_by_group(data, "Metric", B=20, seed=2).iloc[0]
        self.assertEqual(result.N, 2); self.assertEqual(result.Mean, 3.)

    def test_STAT04_healthy_recovery_heldout_animal_does_not_train_own_reference(self):
        data = reference_fixture(); heldout = data.AnimalID.eq("Control_ZT3_230925")
        first, _ = stats.healthy_reference_resilience(data)
        perturbed = data.copy(); perturbed.loc[heldout, "T1e_Direct_s"] *= 7.
        second, models = stats.healthy_reference_resilience(perturbed)
        self.assertEqual(set(models.NLOOModels), {5})
        for column in ["ResilienceResidual", "PrimaryResilienceResidual"]:
            finite = heldout & first[column].notna()
            self.assertTrue(finite.any())
            predicted_first = first.loc[finite, column] + np.log(data.loc[finite, "T1e_Direct_s"])
            predicted_second = second.loc[finite, column] + np.log(perturbed.loc[finite, "T1e_Direct_s"])
            np.testing.assert_allclose(predicted_first, predicted_second, rtol=1e-10, atol=1e-10)

    def test_LOAD02_three_protocol_coverage_without_normalizer_is_not_a_slope(self):
        data = reference_fixture().iloc[:3].copy(); data["Peak_RelativeTo2p5Hz"] = np.nan
        result = stats.animal_protocol_slopes(data)
        self.assertEqual(len(result), 1)
        self.assertTrue("RobustnessAbsSlope" not in result or result.RobustnessAbsSlope.isna().all())

    def test_STAT05_real_statistics_entrypoint_on_synthetic_voltage_only(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp); traces = reference_fixture()
            protocol = traces.drop(columns=["Repeat", "StrictEvokedSelected", "ExtractionStatus"])
            traces.to_csv(root / "traces.csv", index=False); protocol.to_csv(root / "protocol.csv", index=False)
            with contextlib.redirect_stdout(io.StringIO()):
                stats.main(["--trace-csv", str(root / "traces.csv"), "--protocol-csv", str(root / "protocol.csv"),
                            "--output", str(root / "analysis"), "--bootstrap", "20", "--seed", "11"])
            primary = pd.read_csv(root / "analysis/tables/02_primary_animal_phenotypes.csv")
            self.assertEqual(primary.AnimalID.nunique(), 7)
            self.assertEqual(len(primary), 14)
            self.assertEqual(set(primary.Domain), {"VoltagePXP"})
            self.assertEqual(set(primary.Units), {"V"})
            self.assertEqual(set(primary.TechnicalRepeatCount), {1})
            ref = pd.read_csv(root / "analysis/tables/03_primary_reference_distributions_frequentist.csv")
            self.assertEqual(set(ref[ref.Condition.eq("Control")].N), {5})
            self.assertEqual(set(ref[ref.Condition.eq("Epileptic")].N), {2})
            for name in ["06_animal_robustness_slopes.csv", "07_protocol_resilience_residuals.csv",
                         "08_animal_vulnerability_slopes.csv", "10_integrated_animal_phenotype_vectors.csv"]:
                self.assertTrue((root / "analysis/tables" / name).is_file())


if __name__ == "__main__": unittest.main(verbosity=2)
