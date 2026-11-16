"""INT-01/02/06: synthetic tables, actual dependencies, no recording reads."""
from __future__ import annotations

import argparse
import contextlib
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
BASE = ROOT / "extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE"
CLARIFIED = ROOT / "pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2"
sys.path[:0] = [str(BASE / "src"), str(CLARIFIED / "scripts")]
from kbuffer_full import cli, plotting
import reconcile_sources as reconcile

NAMES = {"VoltagePXP": "RawVoltage_Reconciled", "ExactHistoricalK": "HistoricalCalibratedK_Reconciled"}


def trace(domain):
    return dict(Condition="Control", ZT=3, DateCode="230926", AnimalID="Control_ZT3_230926",
                Region="DH", ProtocolID="10Hz_30s", Repeat=1, ProtocolFamily="Primary300Pulse",
                FrequencyHz=10, StimDuration_s=30, NominalPulses=300, Domain=domain,
                Units="V" if domain == "VoltagePXP" else "mM", ExtractionStatus="SUCCESS",
                StrictEvokedSelected=True, ExtensionUsable=True, CalibrationValid=True,
                CalibrationValidationStatus="VALIDATED",
                CalibrationValidationReason="SYNTHETIC_ORACLE_NOT_PRODUCTION", PeakAmplitude=2.,
                EF_AccumulationOverClearance=2., LogEF_AccumulationOverClearance=0.6931471805599453,
                RiseTime_25_75_s=2., DecayTime_75_25_s=4., T1e_Direct_s=5., PositiveExposure=12.,
                SourceFile="SYNTHETIC_DO_NOT_OPEN.pxp", K_AUC_Fixed_Positive_per_Peak_s=6.,
                UndershootPerPeak=0.1)


class Interfaces(unittest.TestCase):
    def produce(self, root):
        pxp = root / "pxp"; pxp.mkdir()
        pd.DataFrame([trace(d) for d in NAMES]).to_csv(pxp / "all_trace_features.csv", index=False)
        out = root / "reconciled"
        argv = ["reconcile_sources.py", "--manifest", str(CLARIFIED / "config/Cohort_Final.csv"),
                "--pxp-extracted", str(pxp), "--dat-traces", str(root / "absent_dat.csv"),
                "--calibrated-dat-traces", str(root / "absent_cal.csv"), "--output", str(out)]
        with mock.patch.object(sys, "argv", argv), contextlib.redirect_stdout(io.StringIO()):
            reconcile.main()
        return out

    def analyze(self, inp, out, domains=None):
        args = argparse.Namespace(input=str(inp), output=str(out), bootstrap=10, seed=1, domain=domains)
        with mock.patch.object(cli, "_run_statistics") as fit, \
             mock.patch.object(cli, "generate_domain_plots", return_value=[]), \
             mock.patch.object(cli, "cross_domain_analysis", return_value={}), \
             contextlib.redirect_stdout(io.StringIO()):
            code = cli.cmd_analyze(args)
        return code, fit.call_args_list

    def test_INT01_actual_reconciliation_reaches_two_distinct_consumers(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp); inp = self.produce(root)
            code, calls = self.analyze(inp, root / "analysis")
            self.assertEqual(code, 0)
            self.assertEqual(len(calls), 2)
            for call, domain in zip(calls, NAMES):
                tr, pr = call.args[:2]
                self.assertEqual(tr.name, NAMES[domain] + "_trace_features.csv")
                self.assertEqual(pr.name, NAMES[domain] + "_protocol_features.csv")
                self.assertEqual(set(pd.read_csv(tr).Domain), {domain})
                self.assertIn("SourceType", pd.read_csv(tr))
            summary = json.loads((root / "analysis/ANALYSIS_SUMMARY.json").read_text())
            self.assertEqual(summary["InputContract"], "pipeline2-branches-v1")

    def test_INT01_cross_domain_uses_clarified_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp); inp = self.produce(root)
            result = plotting.cross_domain_analysis(inp, root / "analysis")
            self.assertEqual(result["Status"], "SUCCESS")
            self.assertEqual(result["MatchedProtocolRows"], 1)

    def test_INT02_rejects_contract_violations_before_any_statistics(self):
        for defect in ["missing_branch", "missing_file", "missing_column", "wrong_units", "wrong_domain",
                       "mixed_domain", "duplicate", "ambiguous_names", "unknown_version",
                       "unvalidated_k", "wrong_repeat_count"]:
            with self.subTest(defect=defect), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp); inp = self.produce(root)
                vp = inp / (NAMES["VoltagePXP"] + "_protocol_features.csv")
                kp = inp / (NAMES["ExactHistoricalK"] + "_protocol_features.csv")
                if defect == "missing_branch":
                    kp.unlink(); (inp / (NAMES["ExactHistoricalK"] + "_trace_features.csv")).unlink()
                elif defect == "missing_file": kp.unlink()
                elif defect == "ambiguous_names":
                    (inp / "VoltagePXP_protocol_features.csv").write_bytes(vp.read_bytes())
                elif defect == "unvalidated_k":
                    d = pd.read_csv(kp); d["CalibrationValid"] = pd.NA
                    d["CalibrationValidationStatus"] = "UNKNOWN"; d.to_csv(kp, index=False)
                else:
                    d = pd.read_csv(vp)
                    if defect == "missing_column": d = d.drop(columns="Peak_RelativeTo2p5Hz")
                    if defect == "wrong_units": d["Units"] = "mM"
                    if defect == "wrong_domain": d["Domain"] = "ExactHistoricalK"
                    if defect == "mixed_domain": d = pd.concat([d, d.assign(Domain="ExactHistoricalK", Region="VH")])
                    if defect == "duplicate": d = pd.concat([d, d])
                    if defect == "unknown_version": d["InputContractVersion"] = "unrecognized-v999"
                    if defect == "wrong_repeat_count": d["TechnicalRepeatCount"] = 2
                    d.to_csv(vp, index=False)
                with mock.patch.object(cli, "_run_statistics") as fit:
                    with self.assertRaisesRegex(ValueError, "contract|branch|column|Domain|Units|Duplicate|ambiguous|version"):
                        cli.cmd_analyze(argparse.Namespace(input=str(inp), output=str(root / "analysis"),
                                                          bootstrap=10, seed=1, domain=None))
                    fit.assert_not_called()

    def test_INT02_one_domain_requires_explicit_request(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp); inp = self.produce(root)
            for suffix in ("trace", "protocol"):
                (inp / f'{NAMES["ExactHistoricalK"]}_{suffix}_features.csv').unlink()
            code, calls = self.analyze(inp, root / "analysis", ["VoltagePXP"])
            self.assertEqual(code, 0); self.assertEqual(len(calls), 1)
            summary = json.loads((root / "analysis/ANALYSIS_SUMMARY.json").read_text())
            self.assertEqual(summary["AnalysisScope"], "EXPLICIT_SINGLE_DOMAIN")

    def test_INT02_legacy_DAT_cannot_bypass_source_channel_admission(self):
        for checked_kind, proof in [(kind, proof) for kind in ["trace", "protocol"] for proof in [None, False, True]]:
            with self.subTest(kind=checked_kind, proof=proof), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp); inp = self.produce(root)
                for kind, field in [("trace", "SourceType"), ("protocol", "SelectedSourceTypes")]:
                    path = inp / f"{NAMES['VoltagePXP']}_{kind}_features.csv"
                    d = pd.read_csv(path); d[field] = "DAT_RAW"
                    d["SourceChannelValidated"] = True if kind != checked_kind else proof
                    if kind == "trace":
                        d["SelectedKChannel"] = 1; d["SelectedKChannelLabel"] = "K+"
                        d["SelectedLFPChannel"] = 0; d["DATChannelAdmissionStatus"] = "ADMITTED"
                    d.to_csv(path, index=False)
                if proof is True:
                    code, calls = self.analyze(inp, root / "analysis", ["VoltagePXP"])
                    self.assertEqual(code, 0); self.assertEqual(len(calls), 1)
                else:
                    with mock.patch.object(cli, "_run_statistics") as fit:
                        with self.assertRaisesRegex(ValueError, "[Cc]hannel"):
                            cli.cmd_analyze(argparse.Namespace(input=str(inp), output=str(root / "analysis"),
                                                              bootstrap=10, seed=1, domain=["VoltagePXP"]))
                        fit.assert_not_called()

    def test_INT06_existing_analysis_output_is_never_overwritten(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp); inp = self.produce(root); out = root / "analysis"; out.mkdir()
            sentinel = out / "previous.txt"; sentinel.write_text("unchanged")
            with self.assertRaisesRegex((ValueError, FileExistsError), "exist|fresh"):
                self.analyze(inp, out)
            self.assertEqual(sentinel.read_text(), "unchanged")

    def test_INT06_runner_rejects_existing_run_before_scan(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp); run = root / "base/runs/old_run"; run.mkdir(parents=True); data = root / "data"; data.mkdir()
            base = root / "base"; (base / "bin").mkdir(parents=True)
            executable = base / "bin/kbuffer"; executable.write_text("#!/bin/sh\nexit 19\n"); executable.chmod(0o755)
            proc = subprocess.run(["bash", str(CLARIFIED / "run_clarified_full_dataset.sh"),
                                   "--base-pipeline", str(base), "--data-root", str(data), "--run-root", str(run)],
                                  capture_output=True, text=True)
            self.assertEqual(proc.returncode, 2); self.assertIn("exist", proc.stderr.lower())
            self.assertEqual(list(run.iterdir()), [])

    def test_INT06_failure_records_provenance_and_no_success(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp); run = root / "base/runs/new_run"; data = root / "data"; data.mkdir()
            base = root / "base"; base.mkdir(); (base / "src").symlink_to(BASE / "src")
            (base / "config").symlink_to(BASE / "config")
            proc = subprocess.run(["bash", str(CLARIFIED / "run_clarified_full_dataset.sh"),
                                   "--base-pipeline", str(base), "--data-root", str(data), "--run-root", str(run),
                                   "--python", sys.executable], capture_output=True, text=True)
            self.assertNotEqual(proc.returncode, 0)
            status = json.loads((run / "provenance/RUN_STATUS.json").read_text())
            self.assertEqual(status["Status"], "FAILED")
            self.assertNotIn("SUCCESS:", proc.stdout)
            for name in ["command.txt", "environment_freeze.txt", "source_config_sha256.json", "run.log"]:
                self.assertTrue((run / "provenance" / name).exists(), name)


if __name__ == "__main__": unittest.main(verbosity=2)
