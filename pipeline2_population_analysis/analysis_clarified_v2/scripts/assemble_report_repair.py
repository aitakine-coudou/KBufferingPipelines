#!/usr/bin/env python3
"""Assemble a K-led report package from unchanged R9/R9a and targeted exports.

This is presentation only: no inferential, feature or source-admission calculation.
"""
from pathlib import Path
import argparse,hashlib,json,shutil,re
import numpy as np
import pandas as pd

def read(p):return pd.read_csv(p,low_memory=False)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def fmt(x):return f'{float(x):.3g}' if pd.notna(x) and np.isfinite(float(x)) else 'NA'
def prose(text):
    """Repair prose spacing only; protect scientific notation and named IDs."""
    saved={}
    def protect(match):
        key='@@'+chr(65+len(saved)//26)+chr(65+len(saved)%26)+'@@';saved[key]=match.group(0);return key
    text=re.sub(r'\b(?:R9a|R9|ZT15|ZT8|ZT3)\b|\b\d+(?:\.\d+)?[eE][+-]\d+\b',protect,str(text))
    text=re.sub(r'(?<=[A-Za-z])(?=\d)|(?<=[A-Za-z])(?=[+-]\d)',' ',text)
    text=re.sub(r'(?<=\d)(?=Hz\b|Hz\d|s\b)',' ',text)
    text=re.sub(r'([,;:])(?=\S)',r'\1 ',text)
    text=re.sub(r'(?<=\d), (?=\d{3}(?:\D|$))',',',text)
    text=re.sub(r'(?<=[A-Za-z])\.(?=\d)','. ',text)
    for key,value in saved.items():text=text.replace(key,value)
    return text
def section(title,text,headers=None,table=None):
    words='has|with|all|of|for|at|below|above|than|and|only|both|contains|requires|from|plus|versus|October|repeat|animal|Control|Pilocarpine|historical|Historical|processed|accepted|threshold|minimum|estimate|P|n'
    text=re.sub(r'\b('+words+r')(?=\d)',r'\1 ',text)
    title=re.sub(r'\b('+words+r')(?=\d)',r'\1 ',title)
    text=re.sub(r'(?<=\d)(?=(?:animals|animal|protocols|points|fits|models|traits|tests|metrics|included)\b)',' ',text)
    d=dict(Title=prose(title),Paragraphs=[prose(t) for t in text.strip().split('\n\n')])
    if table is not None:d.update(Headers=[prose(x) for x in headers],Table=[[prose(x) for x in row] for row in table])
    return d
def source_figures(path,placement):
    d=read(path);rows=[]
    if 'Path' in d:
        d=d[d.Path.str.endswith('.pdf')]
        for r in d.to_dict('records'):rows.append(dict(FigureID=r['FigureID'],Domain=r['Domain'],PDF=r['Path'],PNG=r['Path'][:-4]+'.png',Caption=r['Caption'],Placement=('SUPPLEMENT' if str(r.get('ReportSection','')).upper().startswith('SUPPLEMENT') else placement)))
    else:
        for r in d.to_dict('records'):rows.append(r|dict(Placement=r.get('Placement',placement)))
    return rows

def main():
    p=argparse.ArgumentParser();p.add_argument('--run',type=Path,required=True);p.add_argument('--r9',type=Path,required=True);p.add_argument('--r9a',type=Path,required=True);p.add_argument('--release',type=Path,required=True);p.add_argument('--refresh',action='store_true');a=p.parse_args()
    report=a.run/'report';report.mkdir(exist_ok=a.refresh);tables=report/'tables';tables.mkdir(exist_ok=a.refresh)
    frozen={
      'metric_dictionary.csv':a.release/'data/metric_dictionary.csv',
      'sustained_primary_contrasts.csv':a.release/'results/PRIMARY_15_CONTRASTS_PER_DOMAIN.csv',
      'all_protocol_group_summaries.csv':a.r9/'05_corrected_database/protocol_inference/group_summaries.csv',
      'all_protocol_contrasts.csv':a.r9/'05_corrected_database/protocol_inference/contrasts.csv',
      'variability_and_repeatability.csv':a.r9/'05_corrected_database/protocol_inference/biological_variance_decomposition.csv',
      'matched_trial_voltage_historical.csv':a.r9/'06_sensitivities/final/matched_trial_voltage_historical_comparison.csv',
      'domain_trial_selection_aggregation_decomposition.csv':a.r9/'06_sensitivities/final/domain_trial_selection_aggregation_decomposition.csv',
      'r9_reference_scores.csv':a.r9/'07_matched_reference/final/protocol_resilience_residuals.csv',
      'r9_reference_group_contrasts.csv':a.r9/'07_matched_reference/final/matched_reference_group_contrasts.csv',
      'r9a_reference_group_contrasts.csv':a.r9a/'reference/protocol_reference_group_contrasts.csv',
      'r9a_reference_actual_sample_sizes.csv':a.r9a/'reference/protocol_reference_actual_sample_sizes.csv',
      'mixed_vs_equal100_same_animals.csv':a.r9a/'equal100/mixed_vs_equal100.csv'}
    for component in ['equal100','train_extension','mixed_minus_equal100']:
        for name in ['group_summaries','contrasts','multiplicity_families','leave_one_animal_out']:
            frozen[component+'_'+name+'.csv']=a.r9a/component/'population_inference'/(name+'.csv')
    for name,path in frozen.items():
        if (tables/name).exists():assert a.refresh and sha(tables/name)==sha(path)
        else:shutil.copyfile(path,tables/name)
    pd.DataFrame([dict(Output=name,Input=str(path.resolve()),SHA256=sha(path)) for name,path in frozen.items()]).to_csv(tables/'FROZEN_TABLE_COPY_PROVENANCE.csv',index=False)
    primary=read(frozen['sustained_primary_contrasts.csv']);primary=primary[primary.Domain.eq('HistoricalAppliedK')&primary.ContrastType.eq('CONDITION')]
    efrows=[[str(int(r.ZT)),r.Region,f'{r.N_A}/{r.N_B}',fmt(r.Ratio),f'{fmt(r.RatioCI95Low)} to {fmt(r.RatioCI95High)}',fmt(r.AdjustedP)] for r in primary.itertuples()]
    fits=read(a.r9a/'equal100/animal_equal100_challenge_fits.csv');fits=fits[fits.Domain.eq('HistoricalAppliedK')]
    fitrows=[[model,str(int(g.FitStatus.eq('ESTIMATED').sum()))+' /88'] for model,g in fits.groupby('Model')]
    gaps=read(a.run/'qc_gaps/EIGHT_HISTORICAL_EQUAL100_GAPS.csv')
    gap_causes={'240222':'Replay mismatch; identity verified','240325':'Unknown Smooth60 processing state','250127':'No common eligible peak/EF repeat','250327':'Missing accepted decay25% envelope crossing','250211':'SNR below5','250402':'Missing accepted decay landmarks','250424':'No admitted low-frequency historical K state'}
    gaprows=[[r.AnimalID.replace('_ZT'+str(r.ZT)+'_',' '),r.Region,'All three equal100' if r.DateCode==240325 else r.MissingProtocols.replace('_',' ').replace(';','; '),gap_causes[str(r.DateCode)]] for r in gaps.itertuples()]
    questions=read(a.run/'qc_gaps/REMAINING_SOURCE_QUESTIONS.csv')
    questionrows=[[r.AnimalRegion,r.SpecificRecordNeeded,r.CurrentPrimaryDecision] for r in questions.itertuples()]
    wave=read(a.run/'waveform_figures/WAVEFORM_PANEL_ACTUAL_N.csv')
    waverows=[]
    for (c,z),g in wave[wave.Domain.eq('HistoricalAppliedK')].groupby(['Condition','ZT'],sort=False):
        waverows.append(['Pilocarpine' if c=='Epileptic' else c,str(z)]+[str(int(g[g.Region.eq(r)].iloc[0].NWaveformAnimals)) for r in ['DH','VH']])
    main_sections=[
      section('Scientific scope and outcome', '''This report leads with HistoricalAppliedK: recording-specific baseline-relative signals reconstructed using the historically applied transformations and accepted source lineage. hKU means historical K units. Agreement with historical operations or Excel does not independently certify physical mM, physical delta-K, mM/s or absolute resting potassium. The historical-domain measurements remain reportable with that evidence label.

The frozen R9 base and R9a protocol-family addendum are unchanged. This repair supplies the actual processed waveform exports, restores plotting coverage, explains exact omissions and integrates the full core analysis. No population inference, calibration choice, scientific QC threshold, cohort decision or source-admission rule was changed. The voltage and domain/scope sensitivities are in a separate supplement.

The cohort has45 included animals: Control ZT3/8/15 n7/8/6 and Pilocarpine n6/8/10. Control250401 and Epileptic240515 remain excluded; Epileptic ZT15 animal250402 remains included despite its250401 filename alias. Sham240430/240502 are pre-barium Control.43 animals have both regions and two have a single region, giving88 animal-regions per domain. Animal is the independent unit; one valid technical trial remains admissible.'''),
      section('Actual processed10Hz/30s trajectories', '''The first figure is the requested six-panel K tableau: Control/Pilocarpine rows and ZT3/ZT8/ZT15 columns, with DH and VH within each panel. Every displayed trial uses its exact accepted input-wave hash and the frozen feature recipe. Time, reconstructed input, baseline/drift estimate, baseline-relative prefilter state and processed response are exported as full-rate numerical vectors. Historical smoothing is not applied again.

Technical repeats are averaged within animal before equal-weight animal means. Faint lines are individual animals; thick lines are group means, without confidence bands. The stimulation interval is0-30s relative to onset. A common observed display grid uses interpolation only, without extrapolation; full-rate vectors remain available. n is waveform-specific biological n, gated by frozen peak eligibility and successful feature regression, not a count of files or technical repeats. Missing caches were retrieved read-only from exact supported originals where necessary.''',['Condition','ZT','DH waveform n','VH waveform n'],waverows),
      section('Core kinetics, balance, exposure and variability', '''The main figures cover all23 frozen scalar metrics: peak;25-75 rise and75-25 decay durations; matched accumulation and clearance rates; EF and logEF; direct1/e and half-peak recovery; fitted decay tau; return delay; positive/negative exposure and their ratio; normalized exposure; undershoot presence, magnitude and peak ratio; time to peak;10-90 accumulation and90-10 clearance; peak/tau clearance; and bounded EBF accumulation dominance. The accompanying dictionary gives exact definitions, units and gates. All four protocols and full inferential tables accompany the report; sustained10Hz30 is the main scalar display.

EF equals accumulation/clearance, or decay75-25 duration divided by rise25-75 duration under compatible rate definitions. It is a balance, not an automatic ranking of homeostatic quality. Direct threshold-crossing times remain distinct from fitted tau. Tau requires the frozen fit checks, including convergence, at least8 fit points and R-squared at least0.8. A fitted tau cannot replace a missing decay crossing.

Positive exposure retains stimulus-onset to stimulus-offset+120s integration, with full-window/end QC. Detected undershoot magnitude is not set to zero when no undershoot is detected; presence is a separate endpoint. Biological SD, technical dispersion and ICC are plotted separately from frozen variance decomposition. EF dispersion is explicitly on the log scale. Negative ICC is retained. A one-trial animal can contribute its admissible mean but cannot supply within-animal repeatability.

The frozen database has16192 potential animal-protocol/domain/metric rows,15183 eligible and1009 missing. Historical K contributes7495 eligible rows versus7688 voltage rows. Actual n differs by endpoint and stratum;45 is the cohort count, not a universal analysis denominator. Historical240325 remains absent from all historical metrics while its voltage results are retained.'''),
      section('Sustained EF and protocol-matched recovery', '''Historical sustained EF point ratios are lower in Pilocarpine in all six ZT/region strata, but none of the15 frozen primary Holm-adjusted comparisons passes0.05. The table reports Pilocarpine/Control, actual n(P/C) and pointwise95% CIs. A pointwise CI excluding1 is not a multiplicity-adjusted discovery. No unchanged primary or secondary statistics were rerun.

The recovery forest prominently shows the already executed Control-versus-Pilocarpine comparisons at the same domain, ZT, region and protocol, using direct1/e, direct half-peak time, fitted tau and75-25 decay duration. These comparisons do not require overlap with a healthy amplitude-conditioned prediction range. Negative mean differences indicate shorter recovery in Pilocarpine for that endpoint; they do not by themselves establish improved buffering or a cell-specific mechanism. Exact per-cell n, frozen CIs, raw/adjusted P values and family identities are exported. The broader frozen secondary scalar/challenge BH results contain no adjusted discovery.''',['ZT','Region','n P/C','EF P/C','Pointwise95% CI','Holm P'],efrows),
      section('Equal pulse count, sustained stimulation and train extension', '''The equal100 temporal-pattern family contains2.5Hz40s,5Hz20s and10Hz10s, each100 pulses. Frequency and duration covary; equivalent neuronal activation, charge and K release are not established.10Hz30s is a separate sustained300-pulse phenotype. The paired10-Hz extension changes both duration and pulse count, without division by3 and without assuming technical-repeat pairing across protocols.

Equal100 requires all three distinct protocols and common eligible predictor/response trials within each protocol. Six unchanged models estimate observed-response associations: EF versus peak;75-25 clearance versus peak;75-25 clearance versus25-75 accumulation; direct1/e recovery versus peak;90-10 clearance versus peak;90-10 clearance versus10-90 accumulation. Signed slopes, absolute EF-load sensitivity and across-protocol SD(logEF) remain separate. Three-point regressions have one residual degree of freedom. No equal100 contrast passes its declared336-test BH family; minimum historical adjusted P is0.09790.

The train-extension export contains23 endpoint transformations. Eighteen positive endpoints use log(long/short) only when both frozen components are positive; five signed/bounded endpoints use differences. Overall3724/4048 domain/animal-region/metric opportunities are eligible. Positive-AUC total windows differ between30s and10s trains; its contrast is not isolated clearance or input-normalized release. All actual component n, identities and reasons are preserved.

Two historical condition-by-ZT interaction flags have adjusted P0.03104845 within the1242-test train family: DH EBF extension change ZT15 minusZT3 estimate-0.33562, pointwiseCI[-0.50030,-0.17083], with Control/Pilocarpine cell n7/4 and5/10; VH undershoot log extension change ZT15 minusZT8 estimate-2.64291, CI[-3.98947,-1.28471], cell n7/2 and4/6. The latter depends on two Pilocarpine ZT8 animals240404 and250219. Both raw P values are1/20001, the finite20,000-draw plus-one tail boundary with zero observed exceedances. They are qualified exploratory flags, not exact probabilities or established discoveries. Saved leave-one-animal-out point estimates retain their negative signs but do not certify omission-specific inference or stable tail precision.''',['Historical equal100 model','Estimated animal-regions'],fitrows),
      section('Supported reference scores', '''The report plots actual amplitude-conditioned recovery scores, vulnerability and train-extension reference residuals, rather than treating coverage bars as results. References remain exact Domain xZT xRegion xProtocol Control strata with own-Control exclusion and original load support. Reference predictions outside training support are not filled. No protocol-matched deviation score or new reference model was added.

Historical protocol-level amplitude-conditioned recovery is available for170/352 animal-region-protocol opportunities; mixed-protocol vulnerability for38/88. Equal100 vulnerability requires all three supported equal-pulse protocols and is available for33/88; the long-minus-short matched recovery-residual contrast is available for41/88. These supported subsets differ from the unrestricted same-protocol recovery comparisons above.

Reference-score whiskers propagate saved reference-refit uncertainty conditional on target measurements; group intervals additionally use the frozen animal/reference draws. Symbols distinguish ordinary conditional intervals, low-valid-refit intervals and point-only estimates. No reference P values are introduced. In R9a,67/162 group contrasts have conditional intervals,31 are low-n point-only and64 empty;35/67 interval cases have fewer than80% valid refits, with a minimum11.36%. An n1 score can remain visible while its population interval is withheld. These are not assured unconditional95% intervals or physiological certification.'''),
      section('The exact eight historical equal100 robustness omissions', '''All eight requested unavailable historical Robustness fits match frozen R9a exactly. The targeted audit checks24 required protocol slots and44 saved trial rows. The table identifies missing points and scientific causes. No animal was excluded and10Hz30 was never substituted into equal100.

The QC illustrations show the processed trajectory and the accepted full-window decreasing isotonic decay envelope separately. A later rebound/drift can pool the envelope upward even when the processed signal briefly dips below25%. Therefore the documented failures are missing accepted envelope crossings, not necessarily absence of a raw dip. No window was shortened and no crossing manufactured.250211 has SNR1.05934/0.07805, below the unchanged5 threshold, even though one EF value is finite. Here the legacy RawSNR field uses filtered-baseline MAD.

For250127 DH10Hz10, repeat1 has an eligible peak but no25% envelope crossing; repeat2 has eligible scale-invariant EF but its peak is excluded by the unresolved trial-specific prefactor. The common-trial intersection is empty. Joining peak from repeat1 to EF from repeat2 would invent a model point. Source-state cases are distinguished from absent acquisition:240222 has stored outputs with replay mismatch;240325 has known identities but unresolved Smooth60 runtime;250424 low-frequency acquisitions exist but no admitted corresponding historical calibrated states. No new stored-output sensitivity branch was promoted.''',['Animal','Region','Missing protocol(s)','Cause'],gaprows),
      section('Remaining source questions and limits', '''Only the focused records below would address the unresolved historical source states. Landmark/SNR cases are measured limitations under the accepted recipe, not unanswered calibration questions. Existing source snapshots and all rejected originals remain preserved. The physical-reference investigation remains separate; this report does not reopen equation discovery or tune gains to Excel/tissue amplitudes.

Tissue potassium dynamics combine neuronal drive and multiple regulatory processes. These results characterize conditional response phenotypes and observed-response associations, without proving a unique astrocyte mechanism. Reference-load support, missing historical states, sparse three-point slopes, small cells, conditional refit uncertainty and finite interaction-tail precision remain practical limits. None prevents an accurately qualified historical-domain report.''',['Animal/region','Specific record needed','Current decision'],questionrows),
      section('Completeness and reproducibility', '''FIGURE_TO_DATA_COMPLETENESS_LEDGER.csv links each expected plotted trajectory/value to figure, panel, domain, animal or group, protocol, metric, source existence, eligibility, export existence, finite-value availability and actual plotting. Export availability is distinct from an explicit NA result; unavailable measurements are not labelled missing cache merely because their row contains NA. The ledger separates cache/export gaps, deliberate figure scope, unresolved source states, metric QC, undershoot nondetection, reference-load support, insufficient protocols and insufficient reference uncertainty.

The waveforms are exact accepted states processed through unchanged producer functions. Full producer features, Booleans and missingness are compared against frozen rows using the existing1e-9 relative/1e-11 absolute contract and a stricter1e-10/1e-12 diagnostic. Optional blank QC text has only its documented CSV empty-string/NA serialization normalization; no required Boolean or numeric admission gate is relaxed. Full-rate NPZ exports contain the signal and processing states; companion display/interpolation data remain explicitly separate.

The new directory contains editable figure/report scripts, copied frozen table inputs with hashes, processed vectors/configuration/lineage, exact commands, test results, page renders and visual QA. Frozen R9/R9a/release manifests are verified before and after this task. No raw file, old run, calibration, scientific result, Git index or history was changed. The report is delivered for author review; it is not a blanket physical45-animal GO.''')]
    main_sections[2]['Paragraphs'].append('Existing source decisions remain in force:230925 uses the separately versioned authorized repeat/source repairs while its original mistaken outputs remain preserved.250127 retains the unresolved DH prefactor and VH repeated-division restrictions with endpoint-specific invariant-shape admission only. No scale-sensitive endpoint was restored by this report repair.')
    export_status=json.loads((a.run/'waveforms/STATUS.json').read_text())
    main_sections[-1]['Paragraphs'].append(prose(f"All{export_status['FrozenPeakEligibleTrials']} frozen peak-eligible10Hz30 trials have actual processed exports and are plotted:170 historical and175 voltage trials. All{export_status['ProducerFeatureAssertions']:,} producer-feature assertions pass both numerical contracts. The seven omitted trials retain their source exclusions;174/176 animal-region trajectories are displayed across the two domains. The two missing historical animal-regions are240325 DH/VH. All50 eligible ZT3 voltage arrays were recovered from exact original wave identities. The independent figure audit also checks animal-first averaging, scalar/reference points, group overlays and explicit interval omissions."))
    main_sections[2]['Paragraphs']=[prose(t) for t in main_sections[2]['Paragraphs']]
    supplement_sections=[
      section('Voltage and sensitivity supplement', '''This supplement preserves VoltagePXP as a separate electrode-response domain. It accompanies the K-led report and does not replace reconstructed historical K as the primary report domain. Voltage amplitude comparability across sensors remains qualified. Complete processed ZT3 voltage trajectories are recovered from supported original wave states where prior plotting caches were absent; scalar statistics remain unchanged.

The voltage figures reproduce the same core kinetics, recovery, exposure, variability, protocol families and supported reference-score scopes with voltage-specific biological n. No unchanged statistics or reference fits were rerun. Physical concentration uncertainty is not used to suppress available historical-domain results.'''),
      section('Historical-versus-voltage and protocol-scope sensitivity', '''The frozen matched-trial voltage/historical comparison and waveform-versus-selection-versus-aggregation decomposition tables are included unchanged in report/tables. Nonlinear historical transformations can alter shapes as well as amplitudes. Source repairs, different metric eligibility, technical selections and aggregation are separate effects; a domain comparison on different trial sets is not a pure calibration comparison.

Original mixed-protocol slopes remain secondary MIXED_PROTOCOL_RESPONSE_AMPLITUDE_ASSOCIATION. The matched mixed-minus-equal100 figures use identical animals and shared-protocol common-trial aggregates. No matched contrast passes the432-test within-domain BH family (minimum historical0.08392, voltage0.24107). They diagnose scope dependence without choosing the scope that yields significance.

Scope changes can be large: Control ZT8 animal240214 VH direct-recovery slope changes from historical mixed0.398 to equal100-5.563. In matched historical ZT3 VH Control/Pilocarpine n7/6, signed EF slopes change from-0.335/+0.643 to-0.963/+0.353, while absolute slope means change from0.423/0.643 to0.963/0.457, reversing the descriptive absolute comparison. Signed direction and absolute sensitivity answer different questions.

Voltage does not reproduce either historical train-extension BH flag. That domain distinction, finite-tail resolution and the sparse undershoot cell remain qualifications; it is not justification for selecting a calibration or modifying multiplicity. Additional targeted QC figures preserve rejected scale-sensitive states only as diagnostics, without admitting their amplitudes into primary analysis.''')]
    allfig=[]
    allfig+=source_figures(a.run/'waveform_figures/FIGURE_MANIFEST.csv','MAIN')
    core=source_figures(a.run/'core_results/layout_v2/ledger_completion/FIGURE_PAIR_MANIFEST_COMPLETED.csv','MAIN')
    for f in core:
        if f['FigureID'].startswith('frozen_mixed'):f['Placement']='SUPPLEMENT'
    allfig+=core
    allfig+=source_figures(a.run/'core_results/voltage/ledger_completion/FIGURE_PAIR_MANIFEST_COMPLETED.csv','SUPPLEMENT')
    allfig+=source_figures(a.run/'protocol_results/FIGURE_MANIFEST.csv','MAIN')
    # QC audit owns its manifest/ledger; figures are diagnostics, not re-admission.
    qmanifest=a.run/'qc_gaps/processed_qc_v2/QC_FIGURE_MANIFEST.csv'
    if qmanifest.exists():allfig+=source_figures(qmanifest,'MAIN')
    else:
        q=a.run/'qc_gaps/processed_qc_v2/TARGETED_PROCESSED_QC.pdf'
        allfig.append(dict(FigureID='TARGETED_PROCESSED_QC',Domain='HistoricalAppliedK',PDF=str(q.resolve()),PNG=str(q.with_suffix('.png').resolve()),Placement='MAIN',Caption='Exact eight targeted QC trials; processed trajectories versus accepted isotonic envelopes; thresholds/windows unchanged.'))
    # Stable scientific reading order: K tableau then protocol-matched recovery.
    order=['processed_tableau_HistoricalAppliedK','core_protocol_matched_recovery_effects','core_sustained_metrics_1','core_sustained_metrics_2','core_sustained_metrics_3',
      'core_biological_and_technical_variability','equal100_temporal_patterns_HistoricalAppliedK','equal100_challenge_HistoricalAppliedK','train_extension_HistoricalAppliedK',
      'supported_amplitude_conditioned_recovery','supported_vulnerability_and_extension_reference','matched_reference_group_effects','TARGETED_PROCESSED_QC']
    mainfig=[f for f in allfig if f['Placement']=='MAIN' and f['Domain']=='HistoricalAppliedK']
    mainfig.sort(key=lambda f:order.index(f['FigureID']) if f['FigureID'] in order else len(order))
    suppfig=[f for f in allfig if f not in mainfig]
    payloads=[dict(Name='K_MAIN',Title='Population extracellular potassium dynamics',Subtitle='HistoricalAppliedK scientific report | frozen R9 + R9a | targeted report repair',Sections=main_sections,Figures=mainfig),
      dict(Name='VOLTAGE_SENSITIVITY_SUPPLEMENT',Title='Voltage and sensitivity supplement',Subtitle='Separate domain and protocol-scope diagnostics | frozen R9 + R9a',Sections=supplement_sections,Figures=suppfig)]
    index=[]
    for payload in payloads:
        payload.update(RunID=a.run.name,Date='19 October 2026')
        for i,f in enumerate(payload['Figures'],1):f['ReportFigureNumber']=('K' if payload['Name']=='K_MAIN' else 'S')+str(i);index.append(f|dict(Report=payload['Name']))
        (report/(payload['Name']+'_CONTENT.json')).write_text(json.dumps(payload,indent=2))
        md=['# '+payload['Title'],payload['Subtitle'],'Historical hKU is not independently certified physical mM.']
        for s in payload['Sections']:
            md+=['## '+s['Title'],*s['Paragraphs']]
            if 'Table' in s:
                md+=['| '+' | '.join(s['Headers'])+' |','| '+' | '.join(['---']*len(s['Headers']))+' |']
                md+=['| '+' | '.join(str(x).replace('|','/') for x in r)+' |' for r in s['Table']]
        for f in payload['Figures']:md+=['## Figure '+f['ReportFigureNumber']+' - '+f['FigureID'],f['Caption'],f"![{f['FigureID']}]({f['PNG']})"]
        (report/(payload['Name']+'.md')).write_text('\n\n'.join(md))
    pd.DataFrame(index).to_csv(report/'FINAL_FIGURE_INDEX.csv',index=False)
    print(json.dumps(dict(MainFigures=len(mainfig),SupplementFigures=len(suppfig),FrozenTablesCopied=len(frozen),NewInference=False)))
if __name__=='__main__':main()
