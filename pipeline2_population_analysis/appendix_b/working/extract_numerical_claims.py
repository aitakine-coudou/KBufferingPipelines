from pathlib import Path
import hashlib
import json
import pandas as pd

ROOT = Path('/Users/aitakinezzati/Documents/Aiti_Pipeline2_Workspace')
OUT = ROOT / 'appendix_b_delivery'
WORK = OUT / 'working'
TABLES = OUT / 'tables'
WORK.mkdir(exist_ok=True, parents=True)
TABLES.mkdir(exist_ok=True, parents=True)
R9 = ROOT / 'releases/PIPELINE2_R9_NUMERICAL_RELEASE_20261018'
R9A = ROOT / 'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_protocol_family_r9a_20261018T202122Z'
REPAIR = ROOT / 'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/runs/pipeline2_report_repair_20261018T215959Z'
H = 'HistoricalAppliedK'
EF = 'EF_AccumulationOverClearance'
sources = []

def source(path, role):
    path = Path(path)
    sources.append(dict(Source=str(path.relative_to(ROOT)), Role=role,
                        SHA256=hashlib.sha256(path.read_bytes()).hexdigest()))
    return path

def read(path, role):
    return pd.read_csv(source(path, role))

def save(frame, name):
    p = TABLES / name
    if p.exists():
        raise FileExistsError(p)
    frame.to_csv(p, index=False, float_format='%.17g')

con = read(R9/'statistics/protocol/contrasts.csv', 'Executed scalar animal-level effects, CI and P')
groups = read(R9/'statistics/protocol/group_summaries.csv', 'Executed scalar group centers, CI, actual metric n')
families = read(R9/'statistics/protocol/multiplicity_families.csv', 'Declared scalar multiplicity families')
chfam = read(R9/'statistics/challenge/multiplicity_families.csv', 'Declared original challenge family')
chl = read(R9/'statistics/challenge/group_summaries.csv', 'Original mixed challenge group estimates')
chc = read(R9/'statistics/challenge/contrasts.csv', 'Original mixed challenge animal contrasts')
eqg = read(R9A/'equal100/population_inference/group_summaries.csv', 'Three-specific-protocol equal100 group estimates')
eqc = read(R9A/'equal100/population_inference/contrasts.csv', 'Equal100 declared inference')
mixc = read(R9A/'mixed_minus_equal100/population_inference/contrasts.csv', 'Matched scope-difference inference')
tra = read(R9A/'train_extension/population_inference/contrasts.csv', 'Paired train-extension inference')
comparison = read(R9A/'equal100/mixed_vs_equal100.csv', 'Exact matched animal scope identities and values')
ref = read(R9/'reference/matched/reference_actual_sample_sizes.csv', 'Protocol-matched reference score n')
vul = read(R9/'reference/matched/animal_vulnerability_slopes.csv', 'Original mixed vulnerability status')
refa = read(R9A/'reference/protocol_reference_actual_sample_sizes.csv', 'Equal100/train-extension reference coverage')
source(R9/'data/metric_dictionary.csv', 'Accepted operational metric definitions and units')
source(R9A/'DECLARED_ANALYSIS_PLAN.json', 'Addendum design and family declarations')
source(REPAIR/'waveform_figures/WAVEFORM_PANEL_ACTUAL_N.csv', 'Accepted processed tableau curve n')
source(REPAIR/'waveform_figures/processed_tableau_HistoricalAppliedK.pdf', 'Accepted actual processed K tableau')

metrics = [EF, 'T1e_Direct_s', 'PeakAmplitude', 'PositiveExposure', 'PositiveExposurePerPeak_s']
q = con[con.Domain.eq(H) & con.ProtocolID.eq('10Hz_30s') & con.ContrastType.eq('CONDITION') & con.Metric.isin(metrics)].copy()
assert len(q) == 30
assert not q.AdjustedP.lt(.05).any()
primary = con[con.Domain.eq(H) & con.MultiplicityFamily.eq('PRIMARY_10HZ30_EF_15_WITHIN_ZT_CONTRASTS')].copy()
assert len(primary) == 15 and not primary.AdjustedP.lt(.05).any()
save(primary, 'primary_ef_contrasts.csv')
save(q, 'selected_metric_claims.csv')
selected_groups = groups[groups.Domain.eq(H) & groups.ProtocolID.eq('10Hz_30s') & groups.Metric.isin(metrics)].copy()
assert len(selected_groups) == 60
save(selected_groups, 'selected_group_claims.csv')

def ctr(zt, reg, metric):
    z = q[q.ZT.eq(zt) & q.Region.eq(reg) & q.Metric.eq(metric)]
    assert len(z) == 1
    return z.iloc[0]

def grp(zt, reg, metric, condition):
    z = selected_groups[selected_groups.ZT.eq(zt) & selected_groups.Region.eq(reg) & selected_groups.Metric.eq(metric) & selected_groups.Condition.eq(condition)]
    assert len(z) == 1
    return z.iloc[0]

wide, compact = [], []
for zt in [3, 8, 15]:
    for reg in ['DH', 'VH']:
        row = dict(Stratum=f'ZT{zt} {reg}', ZT=zt, Region=reg)
        for metric, tag in zip(metrics, ['EF', 'T1e', 'Peak', 'Exposure', 'ExposurePerPeak']):
            x = ctr(zt, reg, metric)
            row.update({f'{tag}_N_Control':int(x.N_B), f'{tag}_N_Pilocarpine':int(x.N_A),
                        f'{tag}_Effect_PilocarpineMinusControl':x.Estimate,
                        f'{tag}_CI95Low':x.CI95Low, f'{tag}_CI95High':x.CI95High,
                        f'{tag}_PValue':x.PValue, f'{tag}_AdjustedP':x.AdjustedP})
            for cond, lab in [('Control','Control'),('Epileptic','Pilocarpine')]:
                g = grp(zt, reg, metric, cond)
                assert int(g.NAnimals) == int(x.N_B if cond=='Control' else x.N_A)
                row[f'{tag}_Center_{lab}'] = g.Center
            if metric == EF:
                row.update(EF_Ratio_PilocarpineOverControl=x.Ratio,
                           EF_RatioCI95Low=x.RatioCI95Low, EF_RatioCI95High=x.RatioCI95High)
        e, t = ctr(zt, reg, EF), ctr(zt, reg, 'T1e_Direct_s')
        peakc, peakp = grp(zt, reg, 'PeakAmplitude', 'Control'), grp(zt, reg, 'PeakAmplitude', 'Epileptic')
        auc, aup = grp(zt, reg, 'PositiveExposure', 'Control'), grp(zt, reg, 'PositiveExposure', 'Epileptic')
        compact.append(dict(Stratum=row['Stratum'], EF_n_Control_Pilocarpine=f'{int(e.N_B)}/{int(e.N_A)}',
            EF_Pilocarpine_over_Control_CI95=f'{e.Ratio:.2f} [{e.RatioCI95Low:.2f}, {e.RatioCI95High:.2f}]',
            EF_Holm_P=f'{e.AdjustedP:.3f}',
            Direct_t1e_Pilocarpine_minus_Control_s_CI95_n=f'{t.Estimate:.2f} [{t.CI95Low:.2f}, {t.CI95High:.2f}]; {int(t.N_B)}/{int(t.N_A)}',
            Peak_Control_Pilocarpine_uK_n=f'{peakc.Center:.2f}/{peakp.Center:.2f}; {int(peakc.NAnimals)}/{int(peakp.NAnimals)}',
            Positive_exposure_Control_Pilocarpine_uK_s_n=f'{auc.Center:.1f}/{aup.Center:.1f}; {int(auc.NAnimals)}/{int(aup.NAnimals)}'))
        wide.append(row)
save(pd.DataFrame(wide), 'selected_results.csv')
save(pd.DataFrame(compact), 'selected_results_compact.csv')

matched = comparison[comparison.Domain.eq(H) & comparison.ZT.eq(3) & comparison.Region.eq('VH') & comparison.Model.eq('Robustness') & comparison.BothEstimable.eq(True)].copy()
assert matched.groupby('Condition').size().to_dict() == {'Control':7, 'Epileptic':6}
assert matched.SameEqual100TechnicalIDs.eq(True).all()
save(matched, 'challenge_example_matched_animals.csv')
met = 'Robustness_RobustnessAbsSlope'
chrows = []
for scope, frame in [('Mixed', chl), ('Equal100', eqg)]:
    z = frame[frame.Domain.eq(H) & frame.ZT.eq(3) & frame.Region.eq('VH') & frame.Metric.eq(met)].copy()
    assert len(z) == 2
    for _, r in z.iterrows():
        ids = set(str(r.AnimalsUsed).split(';'))
        matchids = set(matched.loc[matched.Condition.eq(r.Condition),'AnimalID'])
        assert ids == matchids
        chrows.append(dict(Scope=scope, Condition=r.Condition, NAnimals=r.NAnimals,
            AbsSlopeMean=r.Center, CI95Low=r.CenterCI95Low, CI95High=r.CenterCI95High))
save(pd.DataFrame(chrows), 'challenge_example.csv')
condcuts = []
for scope, frame, metric in [('Mixed',chc,met),('Equal100',eqc,met),('MixedMinusEqual100',mixc,'MixedMinusEqual100__'+met)]:
    z=frame[frame.Domain.eq(H) & frame.ZT.eq(3) & frame.Region.eq('VH') & frame.Metric.eq(metric) & frame.ContrastType.eq('CONDITION')].copy()
    assert len(z)==1
    z.insert(0,'Scope',scope);condcuts.append(z)
save(pd.concat(condcuts), 'challenge_example_contrasts.csv')
assert not eqc.loc[eqc.Domain.eq(H),'AdjustedP'].lt(.05).any()
assert not mixc.loc[mixc.Domain.eq(H),'AdjustedP'].lt(.05).any()
flags=tra[tra.Domain.eq(H)&tra.AdjustedP.lt(.05)].copy()
assert len(flags)==2
assert flags.PMethod.eq('CENTERED_STRATIFIED_ANIMAL_BOOTSTRAP_INTERACTION_APPROXIMATE').all()
save(flags,'train_extension_provisional_flags.csv')

refh = ref[ref.Domain.eq(H)]
assert refh.NAnimalsInDesign.sum() == 352
assert refh.NPrimaryReferenceEligible.sum() == 170
vh = vul[vul.Domain.eq(H)]
assert len(vh) == 88 and vh.VulnerabilityStatus.eq('ESTIMATED').sum() == 38
avail=[dict(Quantity='Protocol recovery residual', Eligible=170, PotentialSlots=352, UnitOfCount='animal-region-protocol'),
       dict(Quantity='Mixed challenge vulnerability',Eligible=38,PotentialSlots=88,UnitOfCount='animal-region')]
for metric, label, expected in [('Equal100VulnerabilitySlope','Equal100 vulnerability',33),('TrainExtensionRecoveryResidualDifference','Train-extension recovery residual difference',41)]:
    z=refa[refa.Domain.eq(H)&refa.Metric.eq(metric)]
    assert z.NAnimalsInDesign.sum()==88 and z.NEligible.sum()==expected
    avail.append(dict(Quantity=label,Eligible=expected,PotentialSlots=88,UnitOfCount='animal-region'))
save(pd.DataFrame(avail),'reference_availability.csv')

ws=R9/'reproducibility/workspace/extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full'
for f,role in [('scoped_zt3.py','Executed available-case technical aggregation'),
               ('population_inference_r9.py','Executed animal resampling/inference/multiplicity'),
               ('population_analysis_r9.py','Executed common-trial challenge construction'),
               ('challenge_slopes.py','Executed centered log-log OLS challenge definition'),
               ('population_reference_r9.py','Executed reference support, self exclusion, recovery/vulnerability sign'),
               ('pipeline.py','Executed feature mapping, EBF and direct crossing'),
               ('local_trace.py','Executed robust peak, baseline/drift/filter and envelope measurement'),
               ('metric_eligibility.py','Executed endpoint-specific reliability gates')]:
    source(ws/f,role)
source(R9A/'equal100/executed_sources/equal_pulse_r9a.py','Executed equal100 protocol identity and fit construction')
source(ROOT/'extra-analysis/K_BUFFERING_FULL_DATASET_PIPELINE/src/kbuffer_full/protocol_reference_r9a.py','Equal100/reference slope signs and paired reference contrasts')
src=pd.DataFrame(sources).drop_duplicates('Source')
src.to_csv(WORK/'NUMERICAL_CLAIM_SOURCES.csv',index=False)
(WORK/'NUMERICAL_EXTRACTION_STATUS.json').write_text(json.dumps(dict(Status='PASS',Purpose='Read-only selection/reformatting of accepted tables for Appendix B',SelectedStrata=6,SelectedScalarContrastRows=30,SelectedGroupRows=60,PrimaryEFContrasts=15,MatchedChallengeAnimals={'Control':7,'Epileptic':6},SourcesHashed=len(src),NewScientificAnalysis=False,RawRecordingsRead=False,PhysicalCertification=False),indent=2)+'\n')
print(pd.DataFrame(compact).to_string(index=False))
print('Sources hashed:',len(src))
