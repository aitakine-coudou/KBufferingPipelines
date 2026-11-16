"""Synthetic metadata contracts only; numerical/recording operations are forbidden.

Run this file directly, in its own process. The test doubles are intentionally
not a substitute for a production dependency/environment validation.
"""
from __future__ import annotations

import contextlib
import importlib
import io
import json
import os
from pathlib import Path
import sys
import tempfile
import types
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
C = ROOT / "pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2"
B = ROOT / "extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE"
sys.path[:0] = [str(C / "scripts"), str(B / "src")]


def forbidden(*args, **kwargs):
    raise AssertionError("Recording/numerical operation forbidden in metadata fixtures")


# No scientific algorithm is exercised or replaced with a plausible number.
engine = types.ModuleType("k_buffering_local_pipeline")
for name in ("PipelineConfig", "analyze_k_trace", "inverse_monotonic_crossing"):
    setattr(engine, name, forbidden)
sys.modules["k_buffering_local_pipeline"] = engine
sys.modules["kbuffer_full.local_trace"] = engine
scipy = types.ModuleType("scipy")
for name in ("stats", "signal"):
    module = types.ModuleType("scipy." + name)
    module.linregress = forbidden
    setattr(scipy, name, module)
sys.modules["scipy"] = scipy
P = importlib.import_module("kbuffer_full.pipeline")
S = importlib.import_module("kbuffer_full.statistics")
A = importlib.import_module("apply_clarified_ledger")
R = importlib.import_module("reconcile_sources")
F = importlib.import_module("final_preflight")
L = importlib.import_module("build_clarified_ledger")
K = importlib.import_module("calibrate_dat_from_history")
D = importlib.import_module("extract_dat_primary_protocols")
H = importlib.import_module("extract_calibration_provenance")
ABF = importlib.import_module("audit_abf_sources")
N = importlib.import_module("analyze_robustness_non100hz")

AUTHORITY = ROOT / "updated_handover/KABEER_RESOLVED_DATA_LEDGER_2026-10-13.csv"
EXCLUDED = {"Control_ZT3_250401", "Epileptic_ZT8_240515"}
REJECT = (ValueError, SystemExit)


def manifest():
    # Real decision identities; all source files and feature values are fabricated.
    d = pd.read_csv(AUTHORITY, dtype={"DateCode": str})
    d["Include"] = d.FinalPrimaryInclude
    d["RelativeFolder"] = d.SourceFolderRelative
    d["SelectedPXP"] = "SYNTHETIC_FIXTURE.pxp"
    d["FinalPXP"] = d.SelectedPXP
    d["PXPOverride"] = ""
    d["PXPSelectionStatus"] = "UNIQUE"
    d["PXPCandidates"] = d.SelectedPXP
    d["FilenameRegions"] = "DH;VH"
    d["KnownMissingRegions"] = ""
    d["PrimaryRobustnessMinProtocols"] = 3
    d["RecordingLayer"] = "SYNTHETIC_FIXTURE oriens"
    return d


def feature(animal="Control_ZT3_230926", domain="VoltagePXP", **overrides):
    condition, zt, date = animal.split("_")
    row = dict(Condition=condition, ZT=int(zt[2:]), DateCode=date, AnimalID=animal,
               Region="DH", ProtocolID="10Hz_30s", Repeat=1, Domain=domain,
               Units="V" if domain == "VoltagePXP" else "mM", SourceType="SYNTHETIC_FIXTURE",
               ExtractionStatus="SUCCESS", StrictEvokedSelected=True, ExtensionUsable=True,
               ProtocolFamily="Primary300Pulse", FrequencyHz=10., StimDuration_s=30.,
               NominalPulses=300, PeakAmplitude=1., EF_AccumulationOverClearance=2.,
               LogEF_AccumulationOverClearance=float(np.log(2)), Version=P.VERSION,
               TechnicalRepeatCount=1, WaveCacheNPZ="SYNTHETIC_FIXTURE_DO_NOT_OPEN")
    row.update(overrides)
    return row


def producer_row(source, *, failed=False, repeat=1):
    """Reconstruct producer metadata shapes, never execute a recording reader.

    Base pipeline.extract_animal always exports strict/extension flags but
    adds PrimaryUsableAutomated only via successful **feat. DAT main adds
    PrimaryKUsable and Use100HzInPrimaryK on success; failed DAT rows omit
    Use100HzInPrimaryK and **feat. SourceType is added by reconciliation.
    """
    row = feature(Repeat=repeat)
    for name in ("TechnicalRepeatCount", "WaveCacheNPZ", "SourceType"):
        row.pop(name)
    row.update(ExtractionError="synthetic failure" if failed else "",
               ExtractionStatus="FAILED" if failed else "SUCCESS",
               StrictEvokedSelected=not failed, ExtensionUsable=not failed)
    if failed:
        for name in ("PeakAmplitude", "EF_AccumulationOverClearance", "LogEF_AccumulationOverClearance"):
            row.pop(name)
    else:
        row["PrimaryUsableAutomated"] = True
    if source == "PXP":
        row.update(PXPFile="SYNTHETIC_FIXTURE.pxp", PXPWave=f"root:DH_10Hz30_{repeat}",
                   CalibrationProvenance="Raw Igor K-electrode wave")
    elif source == "DAT":
        row.update(SourceChannelValidated=True, SelectedKChannel=1,
                   SelectedKChannelLabel="K+", SelectedLFPChannel=0,
                   DATChannelAdmissionStatus="ADMITTED")
        row.update(Version=D.VERSION, Domain="RawVoltage_DAT", DATFile="SYNTHETIC_FIXTURE.dat",
                   PrimaryKUsable=not failed)
        if failed:
            for name in ("ProtocolFamily", "FrequencyHz", "StimDuration_s", "NominalPulses"):
                row.pop(name)
        else:
            row.update(Use100HzInPrimaryK=False, CalibrationProvenance="UNCALIBRATED_RAW_DAT",
                       WaveCacheNPZ="SYNTHETIC_FIXTURE_DO_NOT_OPEN")
    else:
        raise AssertionError(source)
    return row


class ReachedScience(Exception):
    """A spy stops execution after input admission, before scientific gates/fits."""


class IngressTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="pipeline2-r1-fixture-")
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.m = manifest()

    def csv(self, name, frame):
        p = self.root / name
        p.parent.mkdir(parents=True, exist_ok=True)
        frame.to_csv(p, index=False)
        return p

    def invoke(self, module, args):
        with patch.object(sys, "argv", [module.__name__, *map(str, args)]), contextlib.redirect_stdout(io.StringIO()):
            return module.main()

    def apply(self, d=None):
        d = self.m if d is None else d
        for row in d.itertuples():
            p = self.root / "sources" / row.RelativeFolder
            p.mkdir(parents=True, exist_ok=True)
            (p / row.FinalPXP).write_text("SYNTHETIC_FIXTURE: not a recording")
        return self.invoke(A, ["--scanned-manifest", self.csv("scan.csv", d),
                              "--clarified-ledger", self.csv("ledger.csv", d),
                              "--data-root", self.root / "sources", "--output", self.root / "applied.csv",
                              "--audit", self.root / "path_audit.csv"])

    def preflight_ingress(self, m=None, trace=None, cov=None):
        tr = pd.DataFrame([feature()]) if trace is None else trace
        coverage = pd.DataFrame([feature(Primary10Hz30Available=True, RobustnessEligible=True)]) if cov is None else cov
        self.csv("rec/all_trace_features.csv", tr)
        self.csv("rec/all_protocol_features.csv", pd.DataFrame([feature()]).drop(columns="Repeat"))
        self.csv("rec/protocol_coverage_and_robustness_eligibility.csv", coverage)
        with patch.object(F, "check", side_effect=ReachedScience):
            return self.invoke(F, ["--manifest", self.csv("manifest.csv", self.m if m is None else m),
                                   "--reconciled", self.root / "rec", "--output", self.root / "preflight"])

    def reconcile(self, branch, bad=None):
        # This positive two-domain fixture explicitly represents validated
        # calibration evidence. Unknown-evidence fixtures remain unchanged.
        calibrated = {"CalibrationValid": True, "CalibrationValidationStatus": "VALIDATED"}
        valid = pd.DataFrame([feature(), feature(domain="ExactHistoricalK", **calibrated)])
        channel = {"SourceChannelValidated": True, "SelectedKChannel": 1,
                   "SelectedKChannelLabel": "K+", "SelectedLFPChannel": 0,
                   "DATChannelAdmissionStatus": "ADMITTED"}
        pxp, dat, cal = valid.copy(), pd.DataFrame([feature(**channel)]), pd.DataFrame([feature(domain="HistoricalCalibratedK_DAT", **calibrated, **channel)])
        if bad is not None:
            if branch == "pxp": pxp = pd.concat([pxp, pd.DataFrame([bad])], ignore_index=True)
            elif branch == "dat": dat = pd.concat([dat, pd.DataFrame([bad])], ignore_index=True)
            else: cal = pd.concat([cal, pd.DataFrame([bad])], ignore_index=True)
        self.csv("pxp/all_trace_features.csv", pxp)
        return self.invoke(R, ["--manifest", self.csv("manifest.csv", self.m), "--pxp-extracted", self.root / "pxp",
                              "--dat-traces", self.csv("dat.csv", dat), "--calibrated-dat-traces", self.csv("cal.csv", cal),
                              "--output", self.root / "selected"])

    def cached(self, kind="valid"):
        out = self.root / "extract"
        good = "Control_ZT3_230926"
        cache = out / "cache/Control/ZT3/230926/trial_features.csv"
        cache.parent.mkdir(parents=True, exist_ok=True)
        frame = pd.DataFrame([feature()])
        if kind == "identity": frame.loc[0, "AnimalID"] = "Control_ZT3_230925"
        if kind == "other_animal": frame = pd.DataFrame([feature("Control_ZT3_230925")])
        if kind == "domain": frame.loc[0, "Domain"] = "UnknownDomain"
        if kind == "duplicate": frame = pd.concat([frame, frame], ignore_index=True)
        if kind == "partial": frame = frame.drop(columns="StrictEvokedSelected")
        if kind == "partial_schema": frame = frame.drop(columns="ProtocolFamily")
        if kind == "status": frame.loc[0, "ExtractionStatus"] = "FAILED"
        if kind == "version": frame.loc[0, "Version"] = "stale-version"
        frame.to_csv(cache, index=False)
        if kind == "corrupt": cache.write_text('"unclosed')
        (cache.parent / "fingerprint.txt").write_text("stale" if kind == "stale" else "current")
        orphan = out / "cache/Control/ZT3/999999/trial_features.csv"
        orphan.parent.mkdir(parents=True, exist_ok=True)
        pd.DataFrame([feature("Control_ZT3_999999")]).to_csv(orphan, index=False)
        for animal in EXCLUDED:
            row = feature(animal)
            p = out / f'cache/{row["Condition"]}/ZT{row["ZT"]}/{row["DateCode"]}/trial_features.csv'
            p.parent.mkdir(parents=True, exist_ok=True)
            pd.DataFrame([row]).to_csv(p, index=False)
        def extract(root, row, *args):
            if row["AnimalID"] != good or kind == "failed":
                raise RuntimeError("SYNTHETIC_FIXTURE extraction failure")
            return dict(AnimalID="Control_ZT3_230925" if kind == "status_identity" else good,
                        Status="CACHED", TrialCSV=str(cache), Fingerprint="current", PXP="SYNTHETIC_FIXTURE")
        before = {p: p.read_bytes() for p in out.rglob("trial_features.csv")}
        with patch.object(P, "extract_animal", side_effect=extract):
            result = P.extract_dataset(self.root / "no_recordings", self.csv("manifest.csv", self.m), out, None, None)
        self.assertEqual(before, {p: p.read_bytes() for p in before})
        return result, out

    def test_COH_01_applier_accepts_exact_45(self):
        self.assertEqual(self.apply(), 0)
        d = pd.read_csv(self.root / "applied.csv")
        self.assertEqual(int(d.Include.sum()), 45)
        self.assertEqual(d[d.Include].groupby(["Condition", "ZT"]).size().to_dict(),
                         {("Control", 3): 7, ("Control", 8): 8, ("Control", 15): 6,
                          ("Epileptic", 3): 6, ("Epileptic", 8): 8, ("Epileptic", 15): 10})

    def test_COH_01_preflight_metadata_reaches_gates_without_running_them(self):
        with self.assertRaises(ReachedScience): self.preflight_ingress()
        self.assertFalse((self.root / "preflight/FINAL_PREFLIGHT_STATUS.json").exists())

    def test_COH_02_count_preserving_substitution(self):
        for excluded, included in [("Epileptic_ZT8_240515", "Epileptic_ZT8_240514"),
                                    ("Control_ZT3_250401", "Control_ZT3_230926")]:
            with self.subTest(excluded=excluded):
                d = self.m.copy()
                d.loc[d.AnimalID.eq(excluded), "Include"] = True
                d.loc[d.AnimalID.eq(included), "Include"] = False
                with self.assertRaises(REJECT): self.preflight_ingress(m=d)

    def test_COH_03_excluded_rejected_in_every_source_branch(self):
        for branch, domain in [("pxp", "VoltagePXP"), ("pxp", "ExactHistoricalK"),
                               ("dat", "RawVoltage_DAT"), ("cal", "HistoricalCalibratedK_DAT")]:
            for animal in EXCLUDED:
                with self.subTest(branch=branch, domain=domain, animal=animal):
                    with self.assertRaises(REJECT): self.reconcile(branch, feature(animal, domain))

    def test_COH_03_preflight_rejects_excluded_registry_rows(self):
        with self.assertRaises(REJECT):
            self.preflight_ingress(cov=pd.DataFrame([feature("Epileptic_ZT8_240515", Primary10Hz30Available=True, RobustnessEligible=True)]))

    def test_COH_03_direct_ABF_candidates_aggregates_and_rescue_metadata(self):
        for animal in EXCLUDED:
            d = pd.DataFrame([feature(animal, SourceType="ABF_RAW", CalibrationID="K1_POST_SWITCH")])
            for operation in [lambda x: R.choose_candidates(x, ["ABF_RAW"], "VoltagePXP"), R.aggregate, P.aggregate_trials]:
                with self.subTest(animal=animal, operation=operation), self.assertRaises(ValueError): operation(d)
            row = self.m.loc[self.m.AnimalID.eq(animal)].iloc[0].to_dict()
            with patch.object(P, "_select_pxp", side_effect=forbidden), self.assertRaises(ValueError):
                P.extract_animal(self.root, row, self.root / "direct", {}, [])

    def test_COH_03_valid_reconciliation_preserves_domains_and_inclusion(self):
        self.assertEqual(self.reconcile("pxp"), 0)
        for name in ["all_trace_features.csv", "all_protocol_features.csv",
                     "RawVoltage_Reconciled_trace_features.csv", "HistoricalCalibratedK_Reconciled_trace_features.csv",
                     "protocol_coverage_and_robustness_eligibility.csv"]:
            d = pd.read_csv(self.root / "selected" / name)
            self.assertFalse(set(d.AnimalID) & EXCLUDED, name)
            self.assertTrue(set(d.AnimalID).issubset(set(self.m.loc[self.m.Include, "AnimalID"])), name)
        selected = pd.read_csv(self.root / "selected/all_trace_features.csv")
        self.assertEqual(set(selected.Domain), {"VoltagePXP", "ExactHistoricalK"})

    def test_COH_03_calibration_rejects_before_equation_or_wave_access(self):
        tr = self.csv("dat.csv", pd.DataFrame([feature("Epileptic_ZT8_240515")]))
        # Baseline does not yet accept --manifest. Supply a Namespace to exercise
        # its existing main ingress rather than treating argparse rejection as success.
        args = types.SimpleNamespace(dat_traces=tr, manifest=self.csv("manifest.csv", self.m),
                                     equations=self.root / "none", zeroing=None,
                                     calibration_segments=self.root / "none", output=self.root / "calibration")
        with patch.object(K.argparse.ArgumentParser, "parse_args", return_value=args), patch.object(K, "choose_equation", side_effect=forbidden):
            with self.assertRaises(ValueError): K.main()

    def test_COH_04_orphan_and_excluded_cache_rows_never_enter(self):
        (tr, pr, status), out = self.cached()
        self.assertEqual(set(tr.AnimalID), {"Control_ZT3_230926"})
        self.assertEqual(len(pr), 1)
        self.assertEqual(int(pr.iloc[0].TechnicalRepeatCount), 1)
        self.assertTrue((out / "cache_admission_audit.csv").exists())

    def test_COH_05_manifest_identity_errors(self):
        variants = [pd.concat([self.m, self.m.iloc[[0]]]), self.m.iloc[1:].copy()]
        d = self.m.copy(); d.loc[0, "AnimalID"] = d.iloc[1].AnimalID; variants.append(d)
        d = self.m.copy(); d.loc[0, "DateCode"] = "999999"; variants.append(d)
        for i, d in enumerate(variants):
            with self.subTest(variant=i), self.assertRaises(REJECT): self.preflight_ingress(m=d)

    def test_COH_06_builder_preserves_final_exclusions(self):
        original = AUTHORITY.read_bytes()
        built = L.build(self.m)
        self.assertEqual(set(built.loc[~built.Include, "AnimalID"]), EXCLUDED)
        self.assertEqual(int(built.Include.sum()), 45)
        self.assertTrue(built.loc[built.AnimalID.eq("Epileptic_ZT8_240515"), "AutomatedGateRequired"].eq("EXCLUDED_FROM_PRIMARY").all())
        self.assertEqual(AUTHORITY.read_bytes(), original)

    def test_COH_07_filename_alias_and_one_trial_remain_admissible(self):
        row = feature("Epileptic_ZT15_250402", PXPFile="250401_ZT15_Pilo_Experiment.pxp")
        d = R.aggregate(pd.DataFrame([row]))
        self.assertEqual(d.iloc[0].AnimalID, "Epileptic_ZT15_250402")
        self.assertEqual(d.iloc[0].TechnicalRepeatCount, 1)
        selected, _ = R.choose_candidates(pd.DataFrame([row]), ["SYNTHETIC_FIXTURE"], "VoltagePXP")
        self.assertEqual(selected.iloc[0].PXPFile, "250401_ZT15_Pilo_Experiment.pxp")
        two = R.aggregate(pd.DataFrame([row, row | {"Repeat": 2}]))
        self.assertEqual(len(two), 1)
        self.assertEqual(two.AnimalID.nunique(), 1)
        self.assertEqual(two.iloc[0].TechnicalRepeatCount, 2)

    def test_COH_05_duplicate_unknown_and_mismatched_trace_keys(self):
        d = pd.DataFrame([feature()])
        for bad in [pd.concat([d, d]), pd.DataFrame([feature("Control_ZT3_999999")]),
                    pd.DataFrame([feature(DateCode="230925")])]:
            for operation in [lambda x: R.choose_candidates(x, ["SYNTHETIC_FIXTURE"], "VoltagePXP"), R.aggregate]:
                with self.subTest(rows=len(bad), operation=operation), self.assertRaises(ValueError): operation(bad)

    def test_BOOL_01_canonical_true_false_tokens(self):
        for value, expected in [(True, True), (False, False), (1, True), (0, False),
                                (1., True), (0., False), (" TRUE ", True), (" false ", False), ("1", True), ("0", False)]:
            with self.subTest(value=value): self.assertIs(P._bool(value), expected)

    def test_BOOL_02_required_invalid_tokens_rejected(self):
        for value in [None, np.nan, pd.NA, "", "NA", "unknown", "False?", 2]:
            with self.subTest(value=repr(value)), self.assertRaises(ValueError): P._bool(value)

    def test_BOOL_02_each_required_flag_names_field_and_identity(self):
        for field in ["TraceUsable", "StrictEvokedSelected", "ExtensionUsable", "CalibrationValid"]:
            for value in [None, np.nan, "", "NA", "unknown", "False?", 2]:
                d = pd.DataFrame([feature(**{field: value})])
                with self.subTest(field=field, value=value):
                    with self.assertRaises(ValueError) as error:
                        if field == "CalibrationValid" and (pd.isna(value) or value == ""):
                            # Calibration evidence is optional here, but must
                            # remain strict when a stage explicitly requires it.
                            R.parse_flags(d, required=[field])
                        else:
                            R.normalize(d)
                    self.assertIn(field, str(error.exception))
                    self.assertIn("Control_ZT3_230926", str(error.exception))

    def test_SCHEMA_A_mixed_PXP_DAT_optional_columns_reach_ranking(self):
        pxp = pd.DataFrame([producer_row("PXP"), producer_row("PXP", repeat=2)])
        dat = pd.DataFrame([producer_row("DAT")])
        self.assertNotIn("PrimaryKUsable", pxp)
        self.assertNotIn("Use100HzInPrimaryK", pxp)
        candidates = pd.concat([pxp.assign(SourceType="PXP_RAW_FALLBACK"),
                                dat.assign(SourceType="DAT_RAW")], ignore_index=True)
        # Exercise the same mixed-column shape both directly and after CSV.
        for d in [candidates, pd.read_csv(self.csv("mixed_sources.csv", candidates), dtype={"DateCode": str})]:
            with self.subTest(csv=d is not candidates):
                normalized = R.normalize(d)
                missing = normalized.SourceType.eq("PXP_RAW_FALLBACK")
                for field in ["PrimaryKUsable", "Use100HzInPrimaryK"]:
                    self.assertTrue(normalized.loc[missing, field].isna().all())
                    self.assertEqual(str(normalized[field].dtype), "boolean")
                selected, audit = R.choose_candidates(d, ["DAT_RAW", "ABF_RAW", "PXP_RAW_FALLBACK"], "VoltagePXP")
                self.assertEqual(selected.set_index("Repeat").SourceType.to_dict(), {1: "DAT_RAW", 2: "PXP_RAW_FALLBACK"})
                self.assertEqual(audit.set_index("Repeat").CandidateCount.to_dict(), {1: 2, 2: 1})
                self.assertTrue(audit.SelectedUsable.all())
                self.assertTrue(pd.isna(selected.set_index("Repeat").loc[2, "PrimaryKUsable"]))

    def test_SCHEMA_B_success_and_failure_preserve_valid_traces(self):
        for source in ["PXP", "DAT"]:
            with self.subTest(source=source):
                d = pd.DataFrame([producer_row(source), producer_row(source, failed=True, repeat=2)])
                self.assertTrue(pd.isna(d.iloc[1].PrimaryUsableAutomated))
                admitted = P.admit_rows(pd.read_csv(self.csv("waveforms.csv", d), dtype={"DateCode": str}))
                self.assertEqual(len(admitted), 2)
                self.assertEqual(admitted.iloc[1].ExtractionStatus, "FAILED")
                self.assertFalse(admitted.iloc[1].StrictEvokedSelected)
                self.assertFalse(admitted.iloc[1].ExtensionUsable)
                self.assertTrue(pd.isna(admitted.iloc[1].PrimaryUsableAutomated))
                for operation in [P.aggregate_trials, R.aggregate]:
                    aggregate = operation(admitted.assign(SourceType=source + "_RAW"))
                    self.assertEqual(len(aggregate), 1)
                    self.assertEqual(aggregate.iloc[0].TechnicalRepeatCount, 1)
                    self.assertEqual(aggregate.iloc[0].RepeatIDs, "1")
                    self.assertEqual(aggregate.iloc[0].PeakAmplitude, 1.)

    def test_SCHEMA_C_required_fields_stay_strict_and_override_optional(self):
        cases = [("Include", "manifest"), ("StrictEvokedSelected", "trace"),
                 ("ExtensionUsable", "trace"), ("ExtensionUsable", "protocol"),
                 ("Primary10Hz30Available", "coverage"), ("RobustnessEligible", "coverage")]
        for field, kind in cases:
            for token in [None, "", "False?", 2, "MISSING_COLUMN"]:
                with self.subTest(field=field, kind=kind, token=token):
                    d = self.m.copy() if kind == "manifest" else pd.DataFrame([feature(Primary10Hz30Available=True, RobustnessEligible=True)])
                    if token == "MISSING_COLUMN": d = d.drop(columns=field)
                    else:
                        d[field] = d[field].astype(object)
                        d.loc[d.index[0], field] = token
                    with self.assertRaisesRegex(ValueError, field):
                        if kind == "manifest": P.validate_manifest(d)
                        else: P.admit_rows(d, kind=kind)
        # Optional fields become strict if a consumer explicitly requires them.
        for field in ["PrimaryKUsable", "PrimaryUsableAutomated", "Use100HzInPrimaryK",
                      "CalibrationValid", "CalibrationValidated", "SmoothingStabilityPassed"]:
            with self.subTest(required=field):
                with self.assertRaisesRegex(ValueError, field):
                    R.parse_flags(pd.DataFrame([feature(**{field: None})]), required=[field])
                with self.assertRaisesRegex(ValueError, field):
                    R.parse_flags(pd.DataFrame([feature()]), required=[field])

    def test_SCHEMA_D_optional_unknown_never_provides_affirmative_evidence(self):
        optional = ["PrimaryKUsable", "PrimaryUsableAutomated", "Use100HzInPrimaryK",
                    "CalibrationValid", "CalibrationValidated", "SmoothingStabilityPassed"]
        for domain in ["VoltagePXP", "ExactHistoricalK"]:
            for extraction in ["FAILED", "SUCCESS"]:
                with self.subTest(domain=domain, extraction=extraction):
                    row = producer_row("PXP", failed=True)
                    row.update(Domain=domain, Units="V" if domain == "VoltagePXP" else "mM",
                               ExtractionStatus=extraction, SourceType="PXP_RAW_FALLBACK")
                    d = pd.DataFrame([row | dict.fromkeys(optional, None)])
                    admitted = P.admit_rows(d)
                    for field in optional:
                        self.assertTrue(pd.isna(admitted.iloc[0][field]), field)
                        self.assertFalse(admitted[field].eq(True).any(), field)
                    self.assertEqual(admitted.iloc[0].Domain, domain)
                    self.assertEqual(admitted.iloc[0].Units, row["Units"])
                    selected, audit = R.choose_candidates(admitted, ["PXP_RAW_FALLBACK"], domain)
                    self.assertEqual(selected.iloc[0].SourceSelectionStatus, "NO_USABLE_CANDIDATE")
                    self.assertFalse(audit.iloc[0].SelectedUsable)
                    self.assertTrue(R.aggregate(selected).empty)
                    self.assertTrue(P.aggregate_trials(admitted).empty)
        # Known false and malformed evidence do not turn into optional unknowns.
        for field in optional:
            with self.subTest(field=field):
                with self.assertRaisesRegex(ValueError, field):
                    R.normalize(pd.DataFrame([feature(**{field: "False?"})]))
        for field in ["CalibrationValid", "CalibrationValidated"]:
            with self.subTest(calibration=field), self.assertRaisesRegex(ValueError, field):
                R.normalize(pd.DataFrame([feature(domain="ExactHistoricalK", **{field: False})]))
        with self.assertRaisesRegex(ValueError, "ExtractionStatus"):
            R.normalize(pd.DataFrame([feature(ExtractionStatus="FAILED", PrimaryKUsable=None)]))

    def test_BOOL_03_false_strings_at_candidate_and_aggregate_ingress(self):
        d = pd.DataFrame([feature(StrictEvokedSelected=" False ", ExtensionUsable="False")])
        normalized = R.normalize(d)
        self.assertFalse(bool(normalized.iloc[0].ExtensionUsable))
        selected, _ = R.choose_candidates(d, ["SYNTHETIC_FIXTURE"], "VoltagePXP")
        self.assertEqual(selected.iloc[0].SourceSelectionStatus, "NO_USABLE_CANDIDATE")
        self.assertTrue(R.aggregate(d).empty)
        self.assertTrue(P.aggregate_trials(d).empty)

    def test_BOOL_04_contradictory_statuses_rejected(self):
        for update in [dict(ExtractionStatus="FAILED"), dict(StrictEvokedSelected=False),
                       dict(Domain="ExactHistoricalK", CalibrationValid=False)]:
            with self.subTest(update=update), self.assertRaises(ValueError):
                R.choose_candidates(pd.DataFrame([feature(**update)]), ["SYNTHETIC_FIXTURE"], "VoltagePXP")

    def test_BOOL_05_optional_smoothing_unknown_stays_unknown(self):
        d = R.normalize(pd.DataFrame([feature(SmoothingStabilityPassed=None),
                                      feature(Repeat=2, SmoothingStabilityPassed=" False ")]))
        self.assertTrue(pd.isna(d.iloc[0].SmoothingStabilityPassed))
        self.assertFalse(bool(d.iloc[1].SmoothingStabilityPassed))
        with self.assertRaises(ValueError): R.normalize(pd.DataFrame([feature(SmoothingStabilityPassed="False?")]))

    def test_BOOL_05_empty_and_malformed_coverage_rejected(self):
        good = pd.DataFrame([feature(Primary10Hz30Available=True, RobustnessEligible=True)])
        bad = good.copy(); bad["RobustnessEligible"] = "False?"
        for cov in [good.iloc[:0], bad]:
            with self.subTest(empty=cov.empty), self.assertRaises(REJECT): self.preflight_ingress(cov=cov)

    def test_BOOL_03_BOOL_05_CSV_flags_preserve_false_and_unknown(self):
        d = pd.DataFrame([feature(StrictEvokedSelected="false", ExtensionUsable=" false ", SmoothingStabilityPassed=None),
                          feature(Repeat=2, StrictEvokedSelected="1", ExtensionUsable="True", SmoothingStabilityPassed="False")])
        parsed = R.normalize(pd.read_csv(self.csv("mixed.csv", d), dtype={"DateCode": str}))
        self.assertEqual(parsed.ExtensionUsable.tolist(), [False, True])
        self.assertTrue(pd.isna(parsed.iloc[0].SmoothingStabilityPassed))
        self.assertEqual(parsed.iloc[1].SmoothingStabilityPassed, False)
        for value, expected in [(" False ", False), ("true", True)]:
            cov = pd.DataFrame([feature(Primary10Hz30Available=value, RobustnessEligible=value)])
            admit = F.admit_rows
            def stop(frame, **kwargs):
                parsed = admit(frame, **kwargs)
                if kwargs.get("kind") == "coverage":
                    self.assertEqual(parsed.Primary10Hz30Available.tolist(), [expected])
                    self.assertEqual(parsed.RobustnessEligible.tolist(), [expected])
                    raise ReachedScience
                return parsed
            # Boolean parsing is the R1 contract. R2 independently recomputes
            # coverage; a supplied True flag cannot itself certify availability.
            with patch.object(F, "admit_rows", side_effect=stop):
                self.csv("rec/all_trace_features.csv", pd.DataFrame([feature()]))
                self.csv("rec/all_protocol_features.csv", pd.DataFrame([feature()]).drop(columns="Repeat"))
                self.csv("rec/protocol_coverage_and_robustness_eligibility.csv", cov)
                with self.assertRaises(ReachedScience):
                    self.invoke(F, ["--manifest", self.csv("manifest.csv", self.m), "--reconciled", self.root / "rec", "--output", self.root / "preflight"])
        self.assertFalse((self.root / "preflight/FINAL_PREFLIGHT_STATUS.json").exists())

    def test_CACHE_02_rejects_bad_current_cache_and_preserves_bytes(self):
        for kind in ["identity", "other_animal", "domain", "duplicate", "partial", "partial_schema", "corrupt",
                     "version", "stale", "failed", "status", "status_identity"]:
            with self.subTest(kind=kind):
                (tr, _, statuses), out = self.cached(kind)
                self.assertTrue(tr.empty, kind)
                self.assertFalse(statuses.Status.isin(["SUCCESS", "CACHED"]).any(), kind)
                audit = pd.read_csv(out / "cache_admission_audit.csv")
                self.assertTrue(audit.Status.str.startswith("REJECTED").any())

    def test_COH_03_BOOL_02_manifest_entrypoints_reject_before_readers(self):
        for module in [D, H, ABF]:
            for token in ["False?", None, "true"]:
                with self.subTest(module=module.__name__, token=token):
                    d = self.m.copy().astype({"Include": object})
                    d.loc[d.AnimalID.eq("Epileptic_ZT8_240515"), "Include"] = token
                    args = ["--manifest", self.csv("bad_manifest.csv", d), "--data-root", self.root / "no_recordings", "--output", self.root / module.__name__]
                    if module is D: args += ["--qc-rules", self.root / "no_rules"]
                    with self.assertRaises(REJECT): self.invoke(module, args)

    def test_COH_03_BOOL_02_base_extractor_rejects_manifest_before_reader(self):
        d = self.m.copy().astype({"Include": object}); d.loc[0, "Include"] = None
        with patch.object(P, "extract_animal", side_effect=forbidden), self.assertRaises(ValueError):
            P.extract_dataset(self.root, self.csv("invalid.csv", d), self.root / "base", None, None)

    def test_COH_03_BOOL_04_statistics_and_robustness_ingress(self):
        for module in [S, N]:
            for row in [feature("Epileptic_ZT8_240515"), feature(ExtensionUsable="False?")]:
                with self.subTest(module=module.__name__, row=row["AnimalID"]):
                    p = self.csv("stat_protocol.csv", pd.DataFrame([row]).drop(columns="Repeat"))
                    if module is S:
                        tr = self.csv("stat_trace.csv", pd.DataFrame([row]))
                        with patch.object(S, "technical_repeatability", side_effect=forbidden), self.assertRaises(ValueError):
                            S.main(["--trace-csv", str(tr), "--protocol-csv", str(p), "--output", str(self.root / "stats")])
                    else:
                        with patch.object(N, "fit", side_effect=forbidden), self.assertRaises(ValueError):
                            self.invoke(N, ["--protocol-features", p, "--output", self.root / "rob"])

    def test_CACHE_01_characterization_only_dependency_hashes_still_omitted(self):
        p = self.root / "SYNTHETIC_FIXTURE.pxp"; p.write_bytes(b"aaaa")
        timing = self.root / "timing.csv"; timing.write_text("before")
        row = self.m.iloc[0].to_dict()
        fp = P._fingerprint(p, row, timing, None)
        st = p.stat(); p.write_bytes(b"bbbb"); os.utime(p, ns=(st.st_atime_ns, st.st_mtime_ns))
        timing.write_text("after")
        self.assertEqual(fp, P._fingerprint(p, row, timing, None), "Characterization only: full content-key repair is deferred")


if __name__ == "__main__":
    unittest.main(verbosity=2)
