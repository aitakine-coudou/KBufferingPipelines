#!/usr/bin/env python3
"""Provisional voltage-only exports using the existing statistical estimators.

No raw inputs, concentration inference, source substitution, imputation or
exploratory manifold calculation occurs here. Canonical input CSVs are read only.
"""
from __future__ import annotations

import argparse
import importlib.metadata
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd

BASE = Path(__file__).resolve().parents[3] / "extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE"
sys.path.insert(0, str(BASE / "src"))
from kbuffer_full import statistics as stats
from kbuffer_full.interfaces import CONTRACT, discover_branches, read_table
from kbuffer_full.run_lifecycle import digest, utc_now

STATUS = "PROVISIONAL_VOLTAGE_ONLY"
PRIMARY = {"2.5Hz_40s", "5Hz_20s", "10Hz_10s", "10Hz_30s"}
KEYS = ["ZT", "Condition", "AnimalID", "Region"]
METRICS = ["EF_AccumulationOverClearance", "PeakAmplitude", "AccumulationRate_25_75",
           "ClearanceRate_75_25", "RiseTime_25_75_s", "DecayTime_75_25_s", "T1e_Direct_s",
           "TauDecay_s", "PositiveExposure", "K_AUC_Fixed_Positive_per_Peak_s", "UndershootPerPeak",
           "RobustnessAbsSlope", "PrimaryResilienceResidual", "VulnerabilitySlope",
           "HealthyManifoldDistance"]
METRIC_UNITS = {"PeakAmplitude": "V", "AccumulationRate_25_75": "V/s", "ClearanceRate_75_25": "V/s",
                "RiseTime_25_75_s": "s", "DecayTime_75_25_s": "s", "T1e_Direct_s": "s",
                "TauDecay_s": "s", "PositiveExposure": "V*s", "K_AUC_Fixed_Positive_per_Peak_s": "s"}
PRIMARY_QC_METRICS = {"EF_AccumulationOverClearance", "PeakAmplitude", "AccumulationRate_25_75",
                      "ClearanceRate_75_25", "RiseTime_25_75_s", "DecayTime_75_25_s"}


def admit_load(protocol):
    """A missing/common-source normalizer is not replaced by another estimator."""
    working = protocol.copy(); rows = []
    for key, group in working.groupby(KEYS, dropna=False):
        sources = set()
        for value in group.SelectedSourceTypes:
            if pd.notna(value): sources.update(s.strip() for s in str(value).split(";") if s.strip())
        known = group.SelectedSourceTypes.notna().all() and all(str(v).strip() for v in group.SelectedSourceTypes)
        common_source = known and len(sources) == 1 and sources <= {"DAT_RAW", "PXP_RAW_FALLBACK"}
        normalizer = group.loc[group.ProtocolID.eq("2.5Hz_40s"), "PeakAmplitude"]
        has_normalizer = len(normalizer) == 1 and np.isfinite(normalizer.iloc[0]) and normalizer.iloc[0] > 0
        if not common_source or not has_normalizer:
            working.loc[group.index, "Peak_RelativeTo2p5Hz"] = np.nan
        valid_predictor = np.isfinite(pd.to_numeric(working.loc[group.index, "Peak_RelativeTo2p5Hz"], errors="coerce"))
        status = ("BLOCKED_MIXED_OR_MISSING_SOURCE_SCALE" if not common_source else
                  "NOT_ESTIMABLE_MISSING_2P5_NORMALIZER" if not has_normalizer else "SOURCE_SCALE_CONSISTENT")
        rows.append(dict(zip(KEYS, key)) | {"SourceTypes": ";".join(sorted(sources)), "LoadAdmissionStatus": status,
                    "Has2p5HzNormalizer": bool(has_normalizer), "NFiniteLoadPredictors": int(valid_predictor.sum()),
                    "ChangedField": "Peak_RelativeTo2p5Hz" if not common_source or not has_normalizer else "",
                    "OtherMetricsChanged": False})
    return working, pd.DataFrame(rows)


def metric_counts(frame, columns, scope):
    rows = []
    for key, group in frame.groupby(["ZT", "Condition", "Region"], dropna=False):
        for column in columns:
            values = pd.to_numeric(group.get(column, pd.Series(np.nan, index=group.index)), errors="coerce")
            valid = np.isfinite(values)
            primary_qc = column in PRIMARY_QC_METRICS
            validated = valid & values.gt(0) & group.ExtensionUsable.eq(True)
            rows.append({"ZT": key[0], "Condition": key[1], "Region": key[2], "Scope": scope,
                         "Metric": column, "NAnimals": int(group.loc[valid, "AnimalID"].nunique()),
                         "NFiniteAnimals": int(group.loc[valid, "AnimalID"].nunique()),
                         "NMetricValidatedAnimals": int(group.loc[validated, "AnimalID"].nunique()) if primary_qc else pd.NA,
                         "CountBasis": "FINITE_POSITIVE_PRIMARY_QC_PROVISIONAL" if primary_qc else "FINITE_AFTER_PRIMARY_QC_NOT_METRIC_VALIDATED",
                         "MetricValidationStatus": "PRIMARY_QC_ONLY_PROVISIONAL" if primary_qc else "OPTIONAL_METRIC_ELIGIBILITY_PENDING",
                         "NRows": int(valid.sum()), "NMissingRows": int((~valid).sum()),
                         "Domain": "VoltagePXP", "DomainUnits": "V",
                         "Units": METRIC_UNITS.get(column, "dimensionless"), "AnalysisStatus": STATUS})
    return pd.DataFrame(rows)


def export(frame, destination):
    d = frame.copy(); d["AnalysisStatus"] = STATUS
    d.to_csv(destination, index=False)


def run(args):
    out = Path(args.output); out.mkdir(parents=True, exist_ok=False)
    tables = out / "tables"; tables.mkdir(); audit = out / "audit"; audit.mkdir()
    manifest = {"AnalysisStatus": STATUS, "ExecutionState": "RUNNING", "StartedUTC": utc_now(),
                "RunID": out.name, "InputContract": CONTRACT, "SyntheticFixture": args.synthetic,
                "Domain": "VoltagePXP", "ConcentrationValidity": "NOT_ESTABLISHED",
                "Preflight": {"Status": "NOT_READ"},
                "BootstrapIterations": args.bootstrap, "Seed": args.seed,
                "BayesianReferenceDraws": 50000, "Command": sys.argv,
                "PythonExecutable": sys.executable, "Python": sys.version,
                "Dependencies": {p: importlib.metadata.version(p) for p in ["numpy", "pandas", "scipy", "statsmodels", "scikit-learn"]},
                "ManifoldStatus": "EXPLORATORY_NOT_VALIDATED_NOT_COMPUTED",
                "ManifoldReason": "Non-nested derived reference residuals permit held-out outcome dependence"}
    manifest_path = out / "RUN_SUMMARY.json"; manifest_path.write_text(json.dumps(manifest, indent=2))
    try:
        manifest["Preflight"] = json.loads(Path(args.preflight_status).read_text())
        if manifest["Preflight"].get("Status") not in {"GO", "NO_GO"}:
            raise ValueError("A recorded preflight GO/NO_GO status is required as provenance, not as authorization of concentration")
        branch = discover_branches(args.input, ["VoltagePXP"])[0]
        trace = read_table(branch.trace, "VoltagePXP", "trace", branch.layout)
        canonical = read_table(branch.protocol, "VoltagePXP", "protocol", branch.layout)
        if not trace.ProtocolID.isin(PRIMARY).all() or not canonical.ProtocolID.isin(PRIMARY).all():
            raise ValueError("Provisional primary analysis requires exactly the four authorized protocol identities")
        if "SelectedSourceTypes" not in canonical:
            raise ValueError("Provisional load admission requires explicit SelectedSourceTypes provenance")
        sources = [branch.trace, branch.protocol, Path(args.preflight_status), Path(__file__), Path(stats.__file__)]
        manifest["InputAndSourceSHA256"] = {str(p.resolve()): digest(p) for p in sources}
        manifest_path.write_text(json.dumps(manifest, indent=2))
        protocol, load_audit = admit_load(canonical)
        export(load_audit, audit / "load_source_admission.csv")
        qc_fields = ["DateCode", "ProtocolID", "Repeat", "Domain", "Units", "SourceType", "PXPFile", "PXPWave",
                     "DATFile", "WaveCacheNPZ", "ExtractionStatus", "StrictEvokedSelected", "ExtensionUsable",
                     "AutomatedQCFlags", "QCStatusAutomated", "T1e_Direct_s", "ReturnToBaseline_s",
                     "TauDecay_s", "TauFit_R2", "K_AUC_FixedStart_s", "K_AUC_FixedEnd_s",
                     "AUC_UnresolvedNegativeEndFlag", "UndershootPresent", "UndershootMagnitude", "UndershootPerPeak"]
        optional_qc = trace.reindex(columns=list(dict.fromkeys(KEYS + qc_fields + [c for c in trace if c.startswith(("Tau", "K_AUC", "AUC_", "Undershoot"))])))
        optional_qc["MetricValidationStatus"] = "OPTIONAL_METRIC_ELIGIBILITY_PENDING"
        export(optional_qc, audit / "17_trace_optional_metric_qc.csv")
        primary = protocol[protocol.ProtocolID.eq("10Hz_30s") & protocol.ProtocolFamily.eq("Primary300Pulse") & protocol.ExtensionUsable].copy()
        if primary.empty: raise ValueError("No admitted primary EF rows; no statistical estimates can be produced")
        techpairs, techsum = stats.technical_repeatability(trace)
        descrows = []; bayesrows = []
        for key, group in primary.groupby(["ZT", "Condition", "Region"]):
            x = pd.to_numeric(group.EF_AccumulationOverClearance, errors="coerce").dropna().to_numpy()
            identity = {"ZT": key[0], "Condition": key[1], "Region": key[2]}
            descrows.append(identity | stats.group_reference_stats(x, args.bootstrap, args.seed + len(descrows)))
            bayesrows.append(identity | stats.bayes_reference_posterior(x, 50000, args.seed + 99 + len(bayesrows)))
        desc = pd.DataFrame(descrows); bayes = pd.DataFrame(bayesrows)
        contrasts = stats.primary_contrasts(primary, args.bootstrap, args.seed)
        variability = stats.variability_comparisons(primary, args.bootstrap, args.seed)
        robustness = stats.animal_protocol_slopes(protocol)
        residuals, references = stats.healthy_reference_resilience(protocol)
        vulnerability = stats.vulnerability_from_resilience(residuals)
        pres = residuals[residuals.ProtocolID.eq("10Hz_30s") & residuals.ProtocolFamily.eq("Primary300Pulse")]
        phen = primary.merge(pres[KEYS + ["PrimaryResilienceResidual", "ResilienceResidual"]], on=KEYS, how="left")
        phen = phen.merge(robustness, on=KEYS, how="left").merge(vulnerability, on=KEYS, how="left")
        phen = phen.merge(load_audit[KEYS + ["LoadAdmissionStatus", "Has2p5HzNormalizer"]], on=KEYS, how="left")
        phen["HealthyManifoldDistance"] = np.nan
        phen["HealthyManifoldStatus"] = "EXPLORATORY_NOT_VALIDATED_NOT_COMPUTED"
        components = ["RobustnessAbsSlope", "RobustnessScore_Descriptive", "LogEF_SD_AcrossProtocols",
                      "PrimaryResilienceResidual", "VulnerabilitySlope", "WorstResilienceResidual"]
        for name in components:
            if name not in phen: phen[name] = np.nan
        summaries = [stats.summarize_metric_by_group(phen, name, args.bootstrap, args.seed + 200 + i)
                     for i, name in enumerate(components) if name in phen]
        metric_summary = pd.concat(summaries, ignore_index=True) if summaries else pd.DataFrame()
        metric_tests = stats.pairwise_metric_condition_tests(phen, components[:5], args.bootstrap, args.seed + 500)
        interactions = stats.component_region_condition_interactions(phen,
            ["RobustnessAbsSlope", "LogEF_SD_AcrossProtocols", "PrimaryResilienceResidual", "VulnerabilitySlope"], args.bootstrap, args.seed + 700)
        variance = stats.biological_variance_decomposition(primary, techsum)
        loo = stats.leave_one_animal_out(primary); zt = stats.zt_model(primary)
        sample_sizes = primary.groupby(["ZT", "Condition", "Region"]).agg(NAnimals=("AnimalID", "nunique")).reset_index()
        products = {"01_technical_repeat_pairs.csv": techpairs, "01_technical_repeatability_summary.csv": techsum,
                    "02_primary_animal_phenotypes.csv": primary, "03_primary_reference_distributions_frequentist.csv": desc,
                    "03b_primary_reference_distributions_bayesian.csv": bayes, "04_primary_exact_contrasts.csv": contrasts,
                    "05_biological_variability_comparison.csv": variability, "06_animal_robustness_slopes.csv": robustness,
                    "07_protocol_resilience_residuals.csv": residuals, "07b_healthy_reference_models.csv": references,
                    "08_animal_vulnerability_slopes.csv": vulnerability, "10_integrated_animal_phenotype_vectors.csv": phen,
                    "11_component_group_summaries.csv": metric_summary, "12_component_condition_tests.csv": metric_tests,
                    "12b_component_region_condition_interactions.csv": interactions, "12c_biological_variance_decomposition.csv": variance,
                    "13_leave_one_animal_out.csv": loo, "14_multiZT_condition_region_model.csv": zt}
        for name, table in products.items(): export(table, tables / name)
        export(sample_sizes, audit / "15_primary_sample_sizes.csv")
        counts = pd.concat([metric_counts(phen, METRICS, "PRIMARY_ANIMAL_REGION"),
                            metric_counts(protocol, METRICS[:11], "ALL_PRIMARY_PROTOCOLS")], ignore_index=True)
        counts.to_csv(audit / "16_per_metric_valid_n.csv", index=False)
        manifest.update(ExecutionState="EXECUTED_PROVISIONAL", FinishedUTC=utc_now(),
                        PrimaryAnimals=int(primary.AnimalID.nunique()), PrimaryRows=len(primary),
                        StrictSampleSizes=sample_sizes.to_dict("records"),
                        LoadAdmissionCounts=load_audit.LoadAdmissionStatus.value_counts().to_dict(),
                        OutputSHA256={str(p.relative_to(out)): digest(p) for p in sorted(out.rglob("*.csv"))})
        manifest_path.write_text(json.dumps(manifest, indent=2))
        text = ("# Provisional voltage-only Pipeline 2 analysis\n\n"
                "Status: PROVISIONAL_VOLTAGE_ONLY. This is not a validated 45-animal concentration analysis and does not grant GO.\n\n"
                "Established animal-level estimators and EF/log(EF) conventions are retained. Actual primary and per-metric animal counts are in audit/15 and audit/16. "
                "In audit/16, NAnimals and NFiniteAnimals count finite values; CountBasis and MetricValidationStatus state the limited evidence. "
                "Only core peak/rise/decay/rate/EF metrics receive a provisional primary-QC count in NMetricValidatedAnimals. "
                "Optional tau, direct t1/e, exposure, undershoot and derived components retain missing NMetricValidatedAnimals: their metric-specific eligibility is PENDING. "
                "Finite values are not certified by that count. Audit/17 preserves recorded trace QC flags, fit quality and observation-window/censoring evidence; no optional metric was masked or refit. "
                "Voltage amplitude/exposure/clearance retain V-based units; they are not K concentration or concentration clearance. "
                "Source/gain comparability beyond the recorded source type is not independently certified.\n\n"
                "Only a derived load predictor is masked where animal-region protocols mix or lack source types; canonical inputs and other metrics are unchanged. "
                "Missing 2.5-Hz normalization and missing metric values are not imputed. Audit/load_source_admission.csv records admission and missingness.\n\n"
                "HealthyManifoldDistance is NA and no manifold estimator was executed: the existing nested-reference leakage regression remains failing. "
                "The status is EXPLORATORY_NOT_VALIDATED_NOT_COMPUTED. No table09 is emitted. "
                "Other results remain provisional, including model-based reference intervals and sparse-data component estimates.\n")
        (out / "README.md").write_text(text); (out / "SMALLN_20LAYER_REPORT.md").write_text(text)
        print(json.dumps(manifest, indent=2)); return 0
    except Exception as exc:
        manifest.update(ExecutionState="FAILED", FinishedUTC=utc_now(), Error=f"{type(exc).__name__}: {exc}")
        manifest_path.write_text(json.dumps(manifest, indent=2)); raise


def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True, type=Path); parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--preflight-status", required=True, type=Path)
    parser.add_argument("--bootstrap", type=int, default=20000); parser.add_argument("--seed", type=int, default=20260902)
    parser.add_argument("--synthetic", action="store_true", help="Mark deterministic test-only input provenance")
    args = parser.parse_args(argv)
    if args.bootstrap < 1: raise ValueError("Bootstrap iterations must be positive")
    return run(args)


if __name__ == "__main__": raise SystemExit(main())
