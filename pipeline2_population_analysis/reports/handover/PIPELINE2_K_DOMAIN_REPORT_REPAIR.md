# Pipeline2 targeted K-domain report repair

19 October2026. Completed for author review; no staging, commits, pushes, scientific-source edits or new population inference.

## Deliverables

[Main HistoricalAppliedK scientific report (22 pages,16 figures)](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_report_repair_20261018T215959Z/report/PIPELINE2_HISTORICAL_K_REPORT.pdf)

[Separate voltage/sensitivity supplement (19 pages,17 figures)](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_report_repair_20261018T215959Z/report/PIPELINE2_VOLTAGE_SENSITIVITY_SUPPLEMENT.pdf)

[Complete figure-to-data ledger (78,140 rows)](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_report_repair_20261018T215959Z/report/FIGURE_TO_DATA_COMPLETENESS_LEDGER.csv)

[Exact expected-but-not-plotted items](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_report_repair_20261018T215959Z/report/EXPECTED_BUT_NOT_PLOTTED.csv)

[Point availability with interval omissions](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_report_repair_20261018T215959Z/report/INTERVAL_OMISSIONS_POINT_AVAILABILITY_PRESERVED.csv)

[Remaining source questions](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_report_repair_20261018T215959Z/qc_gaps/REMAINING_SOURCE_QUESTIONS.csv)

[Eight-gap evidence and interpretation](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_report_repair_20261018T215959Z/qc_gaps/EIGHT_GAPS_AND_REMAINING_QUESTIONS.md)

[Actual processed waveform export report](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_report_repair_20261018T215959Z/waveforms/PROCESSED_WAVEFORM_EXPORT_REPORT.md)

[Independent coverage/weighting validation](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_report_repair_20261018T215959Z/coverage_audit_final/qa_summary.json)

[Every-page visual QA](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_report_repair_20261018T215959Z/report/qa/ALL_PAGES_VISUAL_QA.json)

## Scope and scientific outcome

HistoricalAppliedK leads the main report as recording-specific baseline-relative reconstructed historical K, in hKU. Physical mM, independently calibrated physiological delta-K, physical mM/s and absolute resting K are not certified. Voltage is supplementary. All23 R9 scalar metrics, protocol-matched recovery comparisons, biological/technical variability, six-model challenge phenotypes, equal100 and paired10-Hz extension results, and actual supported reference scores are included. Frozen statistical families/P values, finite-tail qualifications and source/cohort decisions remain unchanged.

No new healthy-reference score/model or sensitivity branch was introduced. Mixed-protocol associations remain secondary. Three equal100 protocols are required;10Hz30 never fills a missing equal100 point. Technical repeats are nested within animals, one valid trial remains admissible, and predictor/response must share the same eligible technical trials.

## Processed waveform recovery and regression

352 expected10Hz30 domain-trial slots were reconciled. All345 peak-eligible trials have exact accepted source hashes, actual full-rate processed vectors and final plotted coverage:170 historical and175 voltage. All50 eligible ZT3 voltage trials were recovered read-only from supported original PXP states.174/176 animal-region trajectories are displayed; the two unavailable historical animal-regions are Control240325 DH/VH. No accepted trial remains unplotted because of a missing cache.

Full-rate NPZs contain time, onset-aligned time, accepted input, deglitched input, baseline/drift estimate, prefilter baseline-relative state, processed response and relevant envelopes/landmarks.297 also have full-rate CSV.gz;48 large10kHz traces use full-rate NPZ only, explicitly indexed. Nothing was downsampled for scientific processing. The0.1s figure grid is interpolation on common observed support only, without extrapolation. Technical means precede equal-animal means; individual animals, group means, train interval and actual n are labelled. Panel-specific vertical scales are explicit.

38,640/38,640 unchanged-producer feature assertions pass the existing rtol1e-9/atol1e-11 contract and stricter rtol1e-10/atol1e-12 check. Maximum numerical absolute discrepancy is2.27e-13. Required Booleans and NA patterns remain exact.111 optional AutomatedQCFlags comparisons normalize only the documented empty-string-to-CSV-NA serialization; no missing eligibility/calibration/QC Boolean becomes affirmative. The separate eight targeted QC traces pass894/894 producer-feature assertions.

The seven30s omissions are frozen source decisions: Control240213 VH repeat2 is a duplicated output in both domains (2 rows); Control240325 DH/VH historical repeats have unresolved Smooth60 state (4 rows); Epileptic250429 DH historical repeat2 has unresolved input state (1 row). These are not absent recordings or cache failures. The animal/other eligible repeats remain retained.

## Exact eight historical equal100 robustness gaps

| Animal-region | Frozen blocking evidence |
|---|---|
| Control240222 VH |2.5Hz40 stored outputs/identity exist; recorded-state replay mismatch.|
| Control240325 DH |All three equal100 historical points lack resolved Smooth60 input/runtime.|
| Control240325 VH |Same independently preserved VH limitation.|
| Epileptic250127 DH |10Hz10 peak eligible in repeat1 but EF fails; repeat2 EF eligible but peak scale inadmissible. No common trial.|
| Epileptic250327 VH |5Hz20 accepted full-window isotonic envelopes lack decay25% crossings.|
| Epileptic250211 VH |2.5Hz40 SNR1.05934/0.07805 below frozen5 threshold.|
| Epileptic250402 VH |2.5Hz40 accepted decay landmarks missing.|
| Epileptic250424 VH |No admitted low-frequency historical K states, despite existing acquisitions.|

For landmark failures, processed traces can dip below25% while later rebound/drift pools the full-window decreasing isotonic envelope above the threshold. The four paired QC figures show both objects, thresholds and windows. No threshold, window or crossing was changed. A finite fitted tau does not replace a missing accepted crossing; peak and EF from different repeats are never joined.

## Completeness and reference reporting

The ledger contains78,140 rows for33 delivered figure pairs:13,940 expected items,12,564 plotted items and1,376 omissions. This is figure-item accounting with repeated animal/trial/group appearances, not biological n. There are64,200 NOT_SELECTED_FOR_THIS_FIGURE rows. Exact expected omission counts are592 reference-load exclusions,422 insufficient-protocol items,239 metric-QC failures,85 unresolved-source items and38 undershoot nondetections. No remaining expected omission is a cache/export failure.21 finite reference group points retain plotting while their population intervals are unavailable; interval omission is recorded separately as INSUFFICIENT_REFERENCE_UNCERTAINTY.

Export existence means actual scalar row/file availability including explicit NA; ValueAvailable is separate. Full-rate vector existence is required for waveform rows. SourceExists means the specified recording/file scope, independently distinguished from source-state admission. Diagnostic QC illustrations are explicitly separated from primary endpoint contribution.

Historical protocol-matched recovery comparisons use the same ZT/region/protocol and do not invoke amplitude-support restriction. Amplitude-conditioned residuals, equal100 vulnerability and matched extension scores remain narrower. Low-valid-refit conditional intervals and n<2 point-only results are visibly distinguished; no failed prediction is filled.

## Tests, independent checks and visual review

82 selected tests pass (68 in the combined processing/core/protocol-family run plus14 added gap/ledger/text contracts). Of these33 are new deterministic report/processing contracts. No assertion was suppressed. Initial optional-QC-text serialization failures and first report-layout candidates remain preserved; their fixes affected export comparison/presentation only.

The independent final validator checks73,040 scalar comparisons against frozen rows (maximum discrepancy1.32e-22),4,048 complete sustained metric opportunities,1,392 group overlays,345 processed vector hashes,174 animal means,24 waveform panel n values,66 figure assets and20 input hashes. Equal-animal group means agree within4.44e-16. Negative fixtures detect pooled-trial weighting, dropped finite point-only estimates and QC/cache conflation.

All41 final PDF pages were rendered at1400px and individually inspected. Main22 pages and supplement19 pages are fully accounted for by hashed page-review records. Figures were checked against the ledger, including actual n, domains/units, conditional intervals, QC landmarks and all23 core metrics. Editable JSON/Markdown, native vector PDF/PNG figures, table copies, full-rate inputs and exact source snapshots are retained.

## Exact new source and test paths

No pre-existing scientific source file was edited.111 existing source/test files and125 prior R9a workspace snapshot files match their earlier hashes. Three new task-owned files had been created by delegated workers before the initial task inventory; the preservation report explicitly identifies that timing. All20 new paths below are unstaged/uncommitted:

- [processed_waveform_report_repair.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/processed_waveform_report_repair.py)

- [assemble_report_repair.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/assemble_report_repair.py)

- [audit_equal100_report_gaps.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/audit_equal100_report_gaps.py)

- [audit_unified_report_completeness_repair.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/audit_unified_report_completeness_repair.py)

- [complete_core_report_ledgers_repair.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/complete_core_report_ledgers_repair.py)

- [complete_report_ledger_repair.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/complete_report_ledger_repair.py)

- [export_processed_waveforms_report_repair.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/export_processed_waveforms_report_repair.py)

- [illustrate_equal100_qc_report_repair.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/illustrate_equal100_qc_report_repair.py)

- [merge_processed_waveforms_report_repair.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/merge_processed_waveforms_report_repair.py)

- [plot_historical_core_report_repair.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/plot_historical_core_report_repair.py)

- [plot_processed_tableau_report_repair.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/plot_processed_tableau_report_repair.py)

- [render_equal100_qc_report_repair.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/render_equal100_qc_report_repair.py)

- [render_report_repair_pdf.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/render_report_repair_pdf.py)

- [report_protocol_panels_repair.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/scripts/report_protocol_panels_repair.py)

- [test_core_report_ledger_completion_repair.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_core_report_ledger_completion_repair.py)

- [test_equal100_report_gaps.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_equal100_report_gaps.py)

- [test_historical_core_report_repair.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_historical_core_report_repair.py)

- [test_processed_waveform_report_repair.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_processed_waveform_report_repair.py)

- [test_qc_report_comparison.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_qc_report_comparison.py)

- [test_unified_report_completeness_repair.py](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/pipeline/K_BUFFERING_FULL_DATASET_CLARIFIED_V2/tests/test_unified_report_completeness_repair.py)

## Git and preservation evidence

Branch `codex/pipeline2-finalization-r2`, HEAD `f6cb982c1e89e240dbfece595fd2b0e745a4eb2c`. No staged paths. The17 pre-existing tracked modifications (561 insertions,219 deletions) have an exactly unchanged textual Git diff relative to task start. `git diff --check` passes; all new-source whitespace checks pass. Git status/stat alone omit untracked new code, so use the explicit source inventory and unified new-file patch below.

[Full git status --short](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_report_repair_20261018T215959Z/provenance/git_status_final.txt)

[git diff --stat (pre-existing changes)](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_report_repair_20261018T215959Z/provenance/git_diff_final.stat)

[Relevant textual diff for all20 new source/test files](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_report_repair_20261018T215959Z/provenance/REPORT_REPAIR_NEW_SOURCE_DIFF.patch)

[Preservation and runtime record](/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_report_repair_20261018T215959Z/provenance/PRESERVATION_FINAL.json)

R4,R5,R6,R7,R8,R9,R9a and the frozen release manifests verify4,105 original entries with zero mismatches. Raw/calibration source files were read-only; no full runner, extraction cohort rerun, recalibration, statistical refit, source-selection change, staging, commit, merge or push occurred.

## Reproduction and remaining limits

Start with ACTIVE_OUTPUTS.md and report/FINAL_FIGURE_INDEX.csv. New code is archived under provenance/final_workspace; exact executed commands are in provenance/commands.jsonl and partition command records. PDF generation uses the bundled ReportLab/PyPDF runtime and embedded DejaVu fonts. Full data/feature/config/source hashes are in waveforms/ and provenance/. DELIVERY_SHA256.json freezes this new directory; old candidate directories remain diagnostic only.

The specific four unresolved source-record requests are listed in qc_gaps/REMAINING_SOURCE_QUESTIONS.csv. Physical reference certification remains separate. Known source/QC exclusions, reference support, conditional uncertainty, small cells, three-point slope precision and the two finite-tail exploratory flags remain intact. These are reported limitations rather than reasons to foreground voltage or block the supported historical-domain report.

STOPPED for author review. No next calibration, preflight or statistical task has begun.
