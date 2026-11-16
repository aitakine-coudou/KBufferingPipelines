#!/usr/bin/env python3
"""Read-only reporting from frozen archived outputs. No simulation or revalidation.
Writes manuscript figures and their plotted summary tables. Run from anywhere.
"""
from pathlib import Path
import json, hashlib, textwrap
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'figures/new'; OUT.mkdir(parents=True,exist_ok=True)
DATA=ROOT/'tables/new'; DATA.mkdir(parents=True,exist_ok=True)
registry=[]
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.titlesize':11,'axes.labelsize':10,'savefig.dpi':180,'pdf.fonttype':42})

def load(stage,name):return pd.read_csv(ROOT/'inputs'/stage/name,low_memory=False)
def js(stage,name):return json.loads((ROOT/'inputs'/stage/name).read_text())
def save(fig,name,title,sources,caption,df=None):
    fig.tight_layout()
    for ext in ['png','pdf','svg']:fig.savefig(OUT/(name+'.'+ext),bbox_inches='tight')
    plt.close(fig)
    if df is not None:df.to_csv(DATA/(name+'.csv'),index=False)
    registry.append(dict(figure_id=name,title=title,sources='; '.join(sources),caption=caption,
                         file='figures/new/'+name+'.pdf',png='figures/new/'+name+'.png',
                         sha256=hashlib.sha256((OUT/(name+'.png')).read_bytes()).hexdigest()))

# Fig 00: complete deductive sequence, with the later two-layer diagnostic branch.
fig,ax=plt.subplots(figsize=(13,8.7));ax.axis('off');ax.set(xlim=(0,1),ylim=(0,1))
boxes=[(.02,.76,.28,.16,'1–2  Observable and structural foundation\n37 cells / six currents / seven features\n5,400 proposals → 3,077 robust records'),
       (.36,.76,.28,.16,'3  Non-uniqueness and identifiability\nEffective coordinates / FIM / pairwise\nVoltage equivalence ≠ one mechanism'),
       (.70,.76,.28,.16,'3.1–3.2  Sources and common intervention\n266 current-specific sources\nPartial shared MFA map: 81/266'),
       (.70,.48,.28,.18,'3.3  One source across six currents\nGate-aware completion / frozen stimulation\n12 DH + 8 VH realized Core sources'),
       (.36,.48,.28,.18,'3.3.5–3.3.6  Operator hypotheses\nPrior + repeated Sobol / H0–H3\nCompatibility and classifier kept separate'),
       (.02,.48,.28,.18,'3.3.7  Whole-profile transformation\nEndpoint coverage + peak contrasts\nDH, VH and their difference checked'),
       (.02,.15,.28,.20,'3.3.8  All-source reachability\n40 boundaries × 20 × 6 = 4,800\nRecorded gate: STOP_REVIEW_REQUIRED\nProposed heavy search is not a result'),
       (.36,.15,.28,.20,'3.3.9  Conditional barium diagnostic\nMFA endpoint-admitted subsets frozen\n13 shared Kir factors / 42,120 endpoints\nPeak retained as a second-layer score'),
       (.70,.15,.28,.20,'Final archived interpretation\nConditional two-step endpoint matches\nNo universal full-panel joint map\nLatent Ko remains a Pipeline-2 hypothesis')]
for x,y,w,h,txt in boxes:
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.007',fill=False,linewidth=1.1))
    ax.text(x+w/2,y+h/2,txt,ha='center',va='center',fontsize=10,linespacing=1.45)
for a,b in [((.30,.84),(.36,.84)),((.64,.84),(.70,.84)),((.84,.76),(.84,.66)),((.70,.57),(.64,.57)),((.36,.57),(.30,.57)),((.16,.48),(.16,.35)),((.30,.25),(.36,.25)),((.64,.25),(.70,.25))]:
    ax.annotate('',xy=b,xytext=a,arrowprops={'arrowstyle':'->','lw':1.2})
ax.text(.5,.035,'Archived-results drafting snapshot • Original numerical outputs retained • Separate revalidation branch not used',ha='center',fontsize=10)
save(fig,'N00_full_pipeline_flow','Complete deductive architecture',[],
     'The completed historical sequence ends with a conditional endpoint diagnostic, not a claim that the Stage-3.3.8 joint peak gate was passed.')

# Source completion: distinguish proposal counts, quota-limited structural checks and phenotype qualification.
q=load('stage33','stage33_source_multicurrent_qualification_full.csv')
sq=load('stage33','stage33_source_multicurrent_structural_qualification_full.csv')
rows=[]
for r,g in q.groupby('expected_phenotype'):
    core=g.regularized_path_n_currents_accepted.eq(6)&g.physical_pass_all_currents
    flags=[np.ones(len(g),bool),core,core&g.profile_gate_policy_pass,core&g.profile_gate_policy_pass&g.profile_mechanism_consistent]
    for label,f in zip(['Entered qualification','6/6 + physical','Also gate policy','Also mechanism consistency'],flags):rows.append(dict(region=r,step=label,count=int(f.sum())))
f=pd.DataFrame(rows); fig,ax=plt.subplots(figsize=(10,5.5))
for j,r in enumerate(['DH','VH']):
    g=f[f.region.eq(r)];x=np.arange(4)+(j-.5)*.35;b=ax.bar(x,g['count'],width=.35,label=r);ax.bar_label(b,padding=3)
ax.set_xticks(np.arange(4),['Entered\nqualification','6/6 +\nphysical','Also gate\npolicy','Also mechanism\nconsistency']);ax.set_ylabel('Unique candidate sources');ax.set_ylim(0,205);ax.legend();ax.set_title('Qualification narrows candidate sources to the realized 12-DH / 8-VH panel')
save(fig,'N01_qualification_funnel','Whole-cell source qualification',[ 'stage33/stage33_source_multicurrent_qualification_full.csv','stage33/stage33_source_multicurrent_structural_qualification_full.csv'],
     'Counts are reconstructed from all 224 candidate qualification records. Structural qualification is separately recorded; 20 meet the displayed conjunction. Parent quotas are not reinstated.',f)
fig,axes=plt.subplots(1,2,figsize=(12,4.5))
for ax,r in zip(axes,['DH','VH']):
    g=q[q.expected_phenotype.eq(r)];x=g.groupby(['independent_best_n_currents_accepted','regularized_path_n_currents_accepted']).size().reset_index(name='n')
    ax.scatter(x.iloc[:,0],x.iloc[:,1],s=40+8*x.n,alpha=.7)
    for _,v in x.iterrows():ax.annotate(str(int(v.n)),(v.iloc[0],v.iloc[1]),xytext=(5,5),textcoords='offset points')
    ax.plot([0,6],[0,6],ls='--',lw=.8);ax.set(xlim=(-.3,6.5),ylim=(-.3,6.5),xlabel='Independent-best accepted currents',ylabel='Regularized-path accepted currents',title=f'{r}: {len(g)} candidate sources')
save(fig,'N02_regularized_vs_independent','Independent upper bound versus regularized path',['stage33/stage33_source_multicurrent_qualification_full.csv'],
     'Point labels give source counts. Independent best-per-current selections are an optimistic comparison, whereas the regularized path is the frozen source profile.')

# Manifold audit: interpolation acceptance is not a proven continuous bridge.
m=load('stage33','stage33_source_manifold_interpolation_audit.csv');e=load('stage33','stage33_source_manifold_edge_summary.csv')
fig,axes=plt.subplots(1,2,figsize=(12,4.8))
axes[0].hist(e.CONTROL_accept_fraction,bins=np.linspace(0,1,16));axes[0].set(xlabel='CONTROL accepted fraction along an audited edge',ylabel='Edges',title='84 edges; 16 complete audited corridors')
agg=m.groupby('target_current_na').agg(n=('accepted','size'),accepted=('accepted','sum'),structural_tested=('structural_tested','sum'),robust=('structural_robust_all_five','sum')).reset_index()
x=np.arange(3)
for j,(k,label) in enumerate([('accepted','CONTROL accepted'),('robust','Also structurally robust')]):
    axes[1].bar(x+(j-.5)*.32,agg[k]/agg.n,width=.32,label=label)
axes[1].set_xticks(x,agg.target_current_na);axes[1].set(xlabel='Audit current (nA)',ylabel='Fraction of all interpolation rows',ylim=(0,1),title='1,260 rows; 661 accepted; 640 robust');axes[1].legend(fontsize=8)
save(fig,'N03_manifold','Source-manifold interpolation audit',['stage33/stage33_source_manifold_edge_summary.csv','stage33/stage33_source_manifold_interpolation_audit.csv'],
     'Five interpolation fractions are tested at 50, 100 and 175 nA for 84 edges. Structural tests are conditional on CONTROL acceptance. Discrete successful corridors are not proof that every intermediate point is valid.',agg)
fig,ax=plt.subplots(figsize=(10,4.6));a=m.groupby(['interpolation_fraction','target_current_na']).accepted.mean().unstack()
for cur in a:ax.plot(a.index,a[cur],marker='o',label=f'{cur} nA')
ax.set(xlabel='Interpolation fraction',ylabel='CONTROL accepted fraction',ylim=(0,1.03),title='Acceptance along the sampled interpolation fractions');ax.legend()
save(fig,'N04_manifold_path','Acceptance along interpolation paths',['stage33/stage33_source_manifold_interpolation_audit.csv'],
     'Endpoints and intermediates are tested under the manifold-audit stimulation settings, which need not equal each source’s independently calibrated operating point.',a.reset_index())

# Prior geometry, normalized in the declared transformed coordinate.
f=load('stage33','stage33_operator_focused_bounds.csv');fig,ax=plt.subplots(figsize=(10,11))
summary=[]
for i,v in f.iterrows():
    positive=v.full_lower>0 and v.coordinate!='gate_midpoint_shift_mM'
    trans=np.log if positive else (lambda x:x)
    denom=trans(v.full_upper)-trans(v.full_lower)
    lo=(trans(v.focused_lower)-trans(v.full_lower))/denom;hi=(trans(v.focused_upper)-trans(v.full_lower))/denom
    ax.plot([0,1],[i,i],lw=1,alpha=.22);ax.plot([lo,hi],[i,i],lw=4);summary.append(dict(family=v.operator_family,coordinate=v.coordinate,relative_lo=lo,relative_hi=hi))
ax.set_yticks(np.arange(len(f)),[v.operator_family.replace('alphaS','aS').replace('rhoAlpha','rho')+' | '+v.coordinate.replace('_factor','').replace('gate_midpoint_shift_mM','T50') for _,v in f.iterrows()],fontsize=7)
ax.invert_yaxis();ax.set(xlabel='Position within full allowed transformed-coordinate range',title='Saved prior-focused bounds: proposal information, not independent validation')
save(fig,'N05_proposal_bounds','Full and prior-focused operator bounds',['stage33/stage33_operator_focused_bounds.csv'],
     'The thick interval is the focused proposal region; the thin interval is the full search domain. Positive factors are displayed logarithmically and midpoint shifts linearly.',pd.DataFrame(summary))

# Saved CONTROL voltage and latent trajectories. Each panel preserves all six currents.
tr=load('stage33','stage33_realized_core_CONTROL_trajectories.csv.gz')
source_order=tr[['source_configuration_id','expected_phenotype']].drop_duplicates().sort_values(['expected_phenotype','source_configuration_id'])
manifest=[]
for _,row in source_order.iterrows():
    sid=row.source_configuration_id;r=row.expected_phenotype;g=tr[tr.source_configuration_id.eq(sid)]
    fig,axes=plt.subplots(1,2,figsize=(12,4.1))
    for cur,v in g.groupby('target_current_na'):
        axes[0].plot(v.t_s,v.V_mV,label=str(cur));axes[1].plot(v.t_s,v.Ko_mM,label=str(cur))
    axes[0].set(xlabel='Time (s)',ylabel='Membrane potential (mV)',title='Observable membrane response')
    axes[1].set(xlabel='Time (s)',ylabel='Model Ko (mM)',title='Latent extracellular potassium')
    axes[0].legend(title='Current (nA)',ncol=3,fontsize=7);fig.suptitle(f'{r} | {sid}',fontsize=11)
    name='T_'+sid
    save(fig,name,'Six-current CONTROL trajectories: '+sid,['stage33/stage33_realized_core_CONTROL_trajectories.csv.gz'],
         'Saved trajectories only; no model was rerun. Membrane voltage is the observable layer; Ko is a latent prediction. All six currents of this source are shown.')
    manifest.append(dict(sid=sid,r=r,figure=name))
pd.DataFrame(manifest).to_csv(DATA/'control_trajectory_index.csv',index=False)
# Main text all-source distributions of peak latent and voltage summary, no inferred age matching.
tg=tr.groupby(['source_configuration_id','expected_phenotype','target_current_na']).agg(Vmax=('V_mV','max'),Kmax=('Ko_mM','max'),gate_max=('gate','max')).reset_index()
fig,axes=plt.subplots(1,3,figsize=(12,4.1))
for ax,feat,lab in zip(axes,['Vmax','Kmax','gate_max'],['Maximum Vm (mV)','Maximum latent Ko (mM)','Maximum gate']):
    for r,g in tg.groupby('expected_phenotype'):
        h=g.groupby('target_current_na')[feat].agg(['median','min','max']);line,=ax.plot(h.index,h['median'],marker='o',label=r)
        ax.fill_between(h.index,h['min'],h['max'],alpha=.14)
    ax.set(xlabel='Current (nA)',ylabel=lab);ax.legend()
save(fig,'N06_core_trajectory_summary','All-source CONTROL trajectory summaries',['stage33/stage33_realized_core_CONTROL_trajectories.csv.gz'],
     'Lines summarize the median and shading the source range, not a biological confidence interval. Maximum Vm is absolute voltage rather than baseline-relative peak depolarization.',tg)

# Stage338 recorded reachability.
r=load('stage338','reachability_point_regions.csv');tar=load('stage337','experimental_signature_targets.csv')
fig,axes=plt.subplots(1,2,figsize=(12,4.5))
for ax,region in zip(axes,['DH','VH']):
    g=r[r.r.eq(region)]
    ycol='delta_peak_depolarization_mV' if 'delta_peak_depolarization_mV' in g else 'delta_peak'
    tt=tar[(tar.contrast=='CONTROL_to_MFA')&(tar.feature=='peak_depolarization_mV')&(tar.component=='delta_'+region)].iloc[0]
    ax.axhspan(tt.bootstrap_ci_low,tt.bootstrap_ci_high,alpha=.16);ax.axhline(tt.estimate,ls='--',lw=1,label='Experimental mean contrast')
    ax.scatter(np.arange(len(g)),g[ycol],s=20,label='Recorded boundary operators')
    ax.set(xlabel='Boundary-operator index',ylabel='Peak loading-slope change (mV/sweep)',title=f'{region}: 40 operators on the full source panel');ax.legend(fontsize=8)
save(fig,'N07_reachability','Recorded Stage-3.3.8 reachability result',['stage338/reachability_point_regions.csv','stage338/reachability_gate.json','stage337/experimental_signature_targets.csv'],
     'All-source boundary results are shown relative to the frozen experimental region-specific peak contrast. The archived gate is STOP_REVIEW_REQUIRED; unperformed heavy-search budgets are not displayed as completed simulations.')

# Stage339: all scores are archived, never recalculated from a corrected simulator.
s=load('stage339','conditional_BARIUM_summary.csv');sc=load('stage339','frozen_scenarios.csv');al=load('stage339','frozen_aliases.csv')
p=s.query('lane=="predictive" and minimum_coverage==6').copy()
p['balanced_original']=np.minimum(p.DH_joint_fraction_of_original,p.VH_joint_fraction_of_original)
best=p.sort_values(['balanced_conditional_joint_fraction','DH_joint_success_n','VH_joint_success_n','gamma'],ascending=[False,False,False,True]).drop_duplicates('scenario_id')
best.to_csv(DATA/'stage339_best_primary_by_scenario.csv',index=False)
order=best.scenario_id.tolist();labels={sid:f'S{i+1:02d}' for i,sid in enumerate(order)}
labeldf=sc.copy();labeldf['report_label']=labeldf.scenario_id.map(labels);labeldf.to_csv(DATA/'scenario_aliases.csv',index=False)
scopes=sc.groupby(['original_DH_n','original_VH_n']).size().reset_index(name='scenarios')
fig,axes=plt.subplots(1,2,figsize=(11,4.6))
bars=axes[0].bar(['Imported\naliases','Unique MFA\noperators','Frozen\nscenarios'],[len(al),35,len(sc)]);axes[0].bar_label(bars,padding=3);axes[0].set(ylabel='Count',ylim=(0,92),title='Catalogue deduplication preserves provenance')
bars=axes[1].bar(['12 DH + 8 VH','4 DH + 4 VH'],[29,5]);axes[1].bar_label(bars,padding=3);axes[1].set(ylabel='Frozen scenarios',ylim=(0,34),title='Scenario source scope stays explicit')
save(fig,'N08_catalogue','Conditional barium catalogue and scope',['stage339/freeze_summary.json','stage339/frozen_scenarios.csv','stage339/frozen_aliases.csv'],
     'Eighty aliases collapse to 35 numerical MFA operators and 34 source-population scenarios. Twenty-nine scenarios use the 20-source panel and five use the eight-source convergence subset. Counts are not independent experimental replicates.',scopes)
fig,axes=plt.subplots(2,1,figsize=(12,7),sharex=True)
for ax,lane in zip(axes,['predictive','strict']):
    d=s[(s.lane==lane)&s.minimum_coverage.eq(6)&s.gamma.eq(1)].set_index('scenario_id').loc[order]
    x=np.arange(len(d));ax.bar(x-.18,d.DH_frozen_MFA_accepted_n,width=.36,label='DH');ax.bar(x+.18,d.VH_frozen_MFA_accepted_n,width=.36,label='VH')
    ax.set(ylabel='Frozen MFA 6/6 entries',title=f'{lane.title()} admission; membership frozen before Ba',ylim=(0,13));ax.legend(ncol=2)
axes[-1].set_xticks(np.arange(len(order)),[labels[x] for x in order],rotation=90,fontsize=7)
save(fig,'N09_mfa_admission','MFA-admitted source subsets',['stage339/conditional_BARIUM_summary.csv'],
     'The scenario-specific denominator is the fixed number of MFA-accepted sources in each region. The strict branch has no VH entries at the declared coverage levels and therefore has no two-region conditional score; this is not a zero-valued estimable fraction.')
fig,ax=plt.subplots(figsize=(11,10));matrix=p.pivot(index='scenario_id',columns='gamma',values='balanced_conditional_joint_fraction').reindex(order)
im=ax.imshow(matrix,aspect='auto',vmin=0,vmax=1)
ax.set_yticks(np.arange(len(order)),[labels[x]+(' [8]' if sc.set_index('scenario_id').loc[x,'original_DH_n']==4 else ' [20]') for x in order],fontsize=8)
ax.set_xticks(np.arange(len(matrix.columns)),[f'{x:g}' for x in matrix.columns],rotation=55,ha='right');ax.set(xlabel='Shared incremental Kir factor gamma',ylabel='Frozen scenario [original source count]',title='Predictive 6/6 joint success: weaker regional conditional fraction')
for i in range(len(matrix)):
    for j in range(len(matrix.columns)):
        if matrix.iloc[i,j]>0:ax.text(j,i,f'{matrix.iloc[i,j]:.2f}',ha='center',va='center',fontsize=7)
fig.colorbar(im,ax=ax,label='min(DH joint / DH eligible, VH joint / VH eligible)')
save(fig,'N10_gamma_landscape','Conditional gamma landscape',['stage339/conditional_BARIUM_summary.csv'],
     'Only the sampled gamma=0.0003 supports nonzero predictive 6/6 joint success in both regions. This discrete observation is not a claim that an exact molecular dose or a continuous optimum has been identified.',matrix.reset_index())
positive=best[best.balanced_conditional_joint_fraction.gt(0)].copy();fig,ax=plt.subplots(figsize=(12,5.8));x=np.arange(len(positive))
ax.bar(x-.18,positive.balanced_conditional_joint_fraction,width=.36,label='Conditional balanced fraction')
ax.bar(x+.18,positive.balanced_original,width=.36,label='Original-panel balanced fraction')
ax.set_xticks(x,[labels[row.scenario_id]+f'\nDH {int(row.DH_joint_success_n)}/{int(row.DH_frozen_MFA_accepted_n)}\nVH {int(row.VH_joint_success_n)}/{int(row.VH_frozen_MFA_accepted_n)}' for _,row in positive.iterrows()],fontsize=8)
ax.set(ylabel='Weaker regional fraction',ylim=(0,.82),title='Conditional success and whole-panel coverage answer different questions');ax.legend()
save(fig,'N11_denominators','Conditional and original-panel denominators',['stage339/conditional_BARIUM_summary.csv','stage339/frozen_scenarios.csv'],
     'Labels give joint successes divided by frozen MFA-eligible counts. S01 uses the eight-source diagnostic panel; its conditional 2/3 score corresponds to a 1/4 weaker-region fraction of the original panel. Neither denominator is interchangeable with the other.',positive)
fig,ax=plt.subplots(figsize=(9,4.8));vals=[]
for n in [6,5,4]:
    g=s.query('lane=="predictive" and minimum_coverage==@n');vals.append(g[g.balanced_conditional_joint_fraction.gt(0)].scenario_id.nunique())
bars=ax.bar(['6/6 primary','>=5/6 sensitivity','>=4/6 sensitivity'],vals);ax.bar_label(bars,padding=3)
ax.set(ylabel='Scenarios with at least one shared-gamma joint match in each region',ylim=(0,36),title='Coverage sensitivity does not redefine a full-cell match')
save(fig,'N12_coverage_sensitivity','Primary and partial-profile scenario counts',['stage339/conditional_BARIUM_summary.csv'],
     'Twelve, 21 and 25 scenarios have nonzero joint success at 6/6, at least 5/6 and at least 4/6 respectively. These use separately frozen MFA membership sets, so maxima across the three analyses are not directly comparable.',pd.DataFrame({'minimum_coverage':[6,5,4],'positive_scenarios':vals}))

# Success source identity: a union is descriptive only, never a universal operator.
seq=load('stage339','sequence_source_evidence.csv.gz');prim=seq.query('lane=="predictive" and minimum_coverage==6').copy()
succ=prim[prim.first_layer_joint_success].copy();freq=succ.groupby(['sid','r']).scenario_id.nunique().reset_index(name='successful_scenarios')
fig,ax=plt.subplots(figsize=(11,5.8));freq=freq.sort_values(['r','sid'])
ax.barh(np.arange(len(freq)),freq.successful_scenarios);ax.set_yticks(np.arange(len(freq)),[r.r+' | '+r.sid for _,r in freq.iterrows()],fontsize=7)
ax.set(xlabel='Distinct scenarios with a 6/6 joint success for this source',title='Reuse of source identities across successful scenario records');ax.invert_yaxis()
save(fig,'N13_success_identity','Identity of sources contributing joint success',['stage339/sequence_source_evidence.csv.gz'],
     'The union across scenario/gamma choices includes 12 DH identities but only one VH identity. It is not a claim that one shared operator works for all 13 sources.',freq)

# Second-layer peak comparison, not a gate on the first-layer barium results.
pk=load('stage339','BARIUM_peak_second_layer_only.csv').query('lane=="predictive" and minimum_coverage==6')
key=positive.iloc[0].scenario_id;top=pk[(pk.scenario_id==key)&pk.gamma.eq(.0003)]
fig,axes=plt.subplots(1,3,figsize=(12,4.8))
for ax,comp in zip(axes,['delta_DH','delta_VH','delta_DH_minus_VH']):
    row=top[top.component.eq(comp)].iloc[0]
    ax.errorbar([0],[row.experimental_estimate],yerr=[[row.experimental_estimate-row.experimental_low],[row.experimental_high-row.experimental_estimate]],fmt='o',capsize=6,label='Experimental')
    ax.scatter([1],[row.model_estimate],marker='s',s=65,label='Frozen eligible cohort')
    ax.axhline(0,lw=.7,ls=':');ax.set_xticks([0,1],['Experiment','Model']);ax.set(ylabel='Peak-slope contrast (mV/sweep)',title=comp.replace('delta_DH_minus_VH','DH minus VH').replace('delta_',''))
    ax.text(.5,.98,str(row.second_layer_status).replace('_',' '),transform=ax.transAxes,ha='center',va='top',fontsize=8)
save(fig,'N14_second_layer_example','Endpoint success is distinct from peak transformation',['stage339/BARIUM_peak_second_layer_only.csv','stage339/conditional_BARIUM_summary.csv'],
     'S01 at gamma=0.0003 has conditional first-layer success, but its DH and VH total changes fall outside their experimental intervals even though the difference of those changes is compatible. The peak result did not govern entry or first-layer ranking.',top)
fullpk=pk.groupby(['scenario_id','gamma']).second_layer_compatible.all().rename('all3_peak').reset_index()
joint=p.merge(fullpk,on=['scenario_id','gamma'])
fig,ax=plt.subplots(figsize=(9,5));counts=[int((joint.balanced_conditional_joint_fraction.gt(0)&~joint.all3_peak).sum()),int((joint.balanced_conditional_joint_fraction.le(0)&joint.all3_peak).sum()),int((joint.balanced_conditional_joint_fraction.gt(0)&joint.all3_peak).sum())]
bars=ax.bar(['Joint endpoints only','All three peak contrasts only','Both layers'],counts);ax.bar_label(bars,padding=3);ax.set(ylabel='Scenario–gamma combinations',ylim=(0,15),title='Two layers remain separable in the archived primary predictive result')
save(fig,'N15_two_layer_intersection','Intersection of endpoint and peak evidence',['stage339/conditional_BARIUM_summary.csv','stage339/BARIUM_peak_second_layer_only.csv'],
     'Among primary predictive scenario–gamma records, 12 have two-region joint endpoint success, six match all three total-effect peak contrasts, and none meet both. The second-layer cohort is the frozen MFA-admitted subset, not a subset selected after Ba.')

# Source/current acceptance matrix for the strongest full-panel conditional scenario.
current=load('stage339','BARIUM_current_acceptance.csv.gz');ops=load('stage339','frozen_operators.csv')
fullpositive=positive[positive.DH_original_n.eq(12)];sel=fullpositive.iloc[0];sid=sel.scenario_id
members=prim[(prim.scenario_id==sid)&prim.gamma.eq(sel.gamma)][['sid','r','operator_id']].drop_duplicates()
z=members.merge(current[current.gamma.eq(sel.gamma)],on=['sid','r','operator_id'],how='left',validate='one_to_many')
z['source_label']=z.r+' | '+z.sid
mat=z.pivot(index='source_label',columns='current',values='expected_predictive').reindex(columns=[50,75,100,125,150,175])
fig,ax=plt.subplots(figsize=(10,6.5));im=ax.imshow(mat.astype(float),aspect='auto',vmin=0,vmax=1)
ax.set_xticks(np.arange(6),mat.columns);ax.set_yticks(np.arange(len(mat)),mat.index,fontsize=7)
for i in range(len(mat)):
    for j in range(6):ax.text(j,i,'PASS' if mat.iloc[i,j] else 'FAIL',ha='center',va='center',fontsize=8)
ax.set(xlabel='Current (nA)',title=f'{labels[sid]}: Ba acceptance within the frozen MFA 6/6 subset; gamma={sel.gamma:g}')
save(fig,'N16_fullpanel_current_matrix','Current-level joint evaluation in a full-panel scenario',['stage339/sequence_source_evidence.csv.gz','stage339/BARIUM_current_acceptance.csv.gz'],
     'Every row passed MFA at all six currents before this Ba calculation. The Ba matrix therefore also identifies the same-current two-step successes. Non-admitted sources remain represented in original-panel denominators rather than disappearing from the study.',mat.reset_index())

# Conditional gamma profiles for three predetermined illustrative scenarios.
selids=[positive.iloc[0].scenario_id,fullpositive.iloc[0].scenario_id,fullpositive.iloc[1].scenario_id]
fig,axes=plt.subplots(1,3,figsize=(13,4.5))
for ax,scenario in zip(axes,selids):
    g=p[p.scenario_id.eq(scenario)].sort_values('gamma');x=np.arange(len(g))
    ax.plot(x,g.DH_conditional_joint_fraction,marker='o',label='DH');ax.plot(x,g.VH_conditional_joint_fraction,marker='o',label='VH')
    ax.set_xticks(x,[f'{a:g}' for a in g.gamma],rotation=65,ha='right',fontsize=7)
    ax.set(ylabel='Conditional joint fraction',xlabel='Incremental Kir factor',ylim=(-.03,1.05),title=labels[scenario]);ax.legend(fontsize=8)
save(fig,'N17_gamma_profiles','Regional responses across the shared Kir grid',['stage339/conditional_BARIUM_summary.csv'],
     'Illustrative scenarios are the largest conditional score in the diagnostic panel and the two tied leading full-panel scenarios. Gamma=1 is the BARIUM-protocol control without additional Kir reduction, not the MFA protocol.')

pd.DataFrame(registry).to_csv(ROOT/'provenance/new_figure_manifest.csv',index=False)
print(json.dumps({'new_figures':len(registry),'new_simulations':0,'source_outputs_changed':False},indent=2))
