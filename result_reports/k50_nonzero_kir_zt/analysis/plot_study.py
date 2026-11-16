"""Report-only plots: 50% Pgap intervention and source-informed ZT hypotheses.
Each scientific plot has its own figure. Reads only CSV/CSV.GZ, no model calls.
"""
from pathlib import Path
import json,hashlib,warnings
import numpy as np,pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from mpl_toolkits.mplot3d import Axes3D
R=Path(__file__).resolve().parents[1];O=R/'outputs';F=R/'figures';F.mkdir(exist_ok=True)
IDS=[f'D{i}' for i in range(1,13)]+[f'V{i}' for i in range(1,9)]
Q={'CONTROL':'CONTROL','MFA':'50% gap reduction','MFA_BA':'+ 90% Kir reduction'}
REG=['DH','VH'];ZT=[3,8,15];LOADS=[5,10,12.5,15,20,25];M=[]

def table(n,gk=None):return pd.read_csv((O if gk is None else R/f'gK{gk}'/'outputs')/n)
def primary(d):
 if 'arm' in d:d=d[d.arm.eq('common')]
 if 'formulation' in d:d=d[d.formulation.eq('cumulative')]
 return d

def save(fig,code,title,caption,source,three=False):
 fig.set_size_inches(8.0,5.1 if not three else 6.0)
 if three:
  fig.subplots_adjust(left=.06,right=.84,bottom=.13,top=.94)
  if len(fig.axes)==1:
   zz=fig.axes[0].get_zlabel();fig.axes[0].set_zlabel('');fig.text(.965,.55,zz,rotation=90,ha='center',va='center',fontsize=10)
 else:fig.tight_layout(pad=1.25)
 fig.savefig(F/(code+'.pdf'),bbox_inches='tight');fig.savefig(F/(code+'.png'),dpi=160,bbox_inches='tight');plt.close(fig)
 M.append(dict(id=code,title=title,caption=caption,source=source,pdf='figures/'+code+'.pdf',sha256=hashlib.sha256((F/(code+'.pdf')).read_bytes()).hexdigest()))

def dots(ax,groups,y,label,log=False):
 for i,(name,g) in enumerate(groups):
  v=pd.to_numeric(g[y],errors='coerce').dropna().to_numpy()
  if len(v):
   x=i+np.linspace(-.17,.17,len(v));ax.scatter(x,v,s=24,alpha=.75);ax.plot([i-.22,i+.22],[np.median(v)]*2,lw=2)
  else:ax.text(i,.04,'not estimable',rotation=90,transform=ax.get_xaxis_transform(),ha='center',fontsize=8)
 ax.set_xticks(range(len(groups)),[x[0] for x in groups]);ax.set_ylabel(label)
 if log:ax.set_yscale('log')
 ax.tick_params(axis='x',labelsize=9)

def profiles(g,feature,ylabel,code,title,caption):
 fig,ax=plt.subplots()
 for reg in REG:
  for q in ['CONTROL','MFA','MFA_BA']:
   h=g[(g.region==reg)&(g.condition==q)].groupby('load')[feature].median()
   ax.plot(h.index,h.values,marker='o',linestyle='-' if reg=='DH' else '--',label=reg+' '+Q[q])
 ax.set(xlabel='Sustained bath level during 30-s pulse (mM)',ylabel=ylabel,title=title);ax.legend(fontsize=8,ncol=2)
 save(fig,code,title,caption,'gK5/outputs/analysis_features.csv')

# The fixed baseline ruler and model pairing.
p=primary(table('paired_profile_displacement.csv',5));p=p[p.block.eq('burden')&p.domain.eq('six')]
mat=table('distance_matrix_common_cumulative_burden_six_CONTROL.csv',5).set_index('Unnamed: 0').reindex(index=IDS,columns=IDS)
fig,ax=plt.subplots();im=ax.imshow(mat.to_numpy(),aspect='equal');ax.set_xticks(range(20),IDS,rotation=90);ax.set_yticks(range(20),IDS);ax.axhline(11.5,ls=':',lw=1);ax.axvline(11.5,ls=':',lw=1);fig.colorbar(im,ax=ax,label='Whole-cell burden distance');ax.set_title('Baseline K profiles: fixed twenty-model panel')
save(fig,'A01_baseline_matrix','Baseline potassium-profile geometry','CONTROL reference with passive gK=5. Burden includes log absolute peak, asinh positive exposure and signed endpoint residual at all six loads. Lines separate model labels, not independently sampled biological populations.','gK5/outputs/distance_matrix_common_cumulative_burden_six_CONTROL.csv')
pp=pd.concat([primary(table('paired_profile_displacement.csv',k)).assign(gk=k) for k in [0,5]])
for block,domain,code in [('burden','six','A02_paired_burden'),('recovery','high5','A03_paired_recovery')]:
 a=pp[pp.block.eq(block)&pp.domain.eq(domain)];groups=[]
 for k in [0,5]:
  for q in ['MFA','MFA_BA']:
   for reg in REG:groups.append((f'{reg}\n{q.replace("_BA","+Ba")}\ngK={k}',a[(a.gk==k)&(a.condition==q)&(a.region==reg)]))
 fig,ax=plt.subplots();dots(ax,groups,'distance','Paired distance from same-model CONTROL');ax.set_title('50% effective gap reduction; all Kir coefficients remain positive')
 save(fig,code,'Paired '+block+' displacement','Dots are individual fixed models; horizontal marks are medians. Passive gK=0 and native5 use their own CONTROL rulers, so cross-variant distance magnitudes are not a common physical unit. '+('All six loads included.' if domain=='six' else 'Five-feature kinetic profile at10–25mM; unavailable low-load recovery is not set to zero.'),'both branches: outputs/paired_profile_displacement.csv')
pa=primary(table('pairwise_profile_distances.csv',5));pa=pa[pa.block.eq('burden')&pa.domain.eq('six')&pa.condition.eq('CONTROL')]
fig,ax=plt.subplots()
# Inspect schema without assuming a field alias.
value='distance' if 'distance' in pa else 'profile_distance'
for kind,h in pa.groupby('pair_type'):
 v=np.sort(h[value].dropna());ax.step(v,np.arange(1,len(v)+1)/len(v),where='post',label=f'{kind} ({len(v)} pairs)')
ax.set(xlabel='Baseline burden-profile distance',ylabel='Empirical cumulative fraction',title='Within-region diversity and between-region separation');ax.legend()
save(fig,'A04_baseline_ECDF','Baseline pairwise distributions','All unique pairs are shown. The66 DH,28 VH and96 cross-region pairs are dependent comparisons, not independent biological samples.','gK5/outputs/pairwise_profile_distances.csv')
g=primary(table('analysis_features.csv',5));g=g[g.series.eq('main')]
for args in [('absolute_peak','Absolute K peak (mM)','A05_peak','Peak concentration under common loading'),('t1e','Direct post-input t1/e (s)','A06_t1e','Fractional recovery after input'),('EF','EF = accumulation / clearance','A07_EF','Accumulation–clearance balance'),('AUC','Positive K exposure (mM s)','A09_exposure','Concentration burden over the complete window'),('end','K at180s after onset (mM)','A10_endpoint','Finite-window endpoint, not assumed equilibrium'),('recovery_local_fraction','Signed fraction of decline from local uptake','A11_flux_fraction','What contributes to the descending phase?')]:
 profiles(g,*args,'Regional medians across model cells; not animal confidence intervals. Same bath waveform and exchange in all conditions. Missing recovery records remain absent; coverage is exported separately. Passive gK=5. The combined intervention retains10% Kir. Flux fractions are signed, and can be negative or exceed one when pathways oppose one another.')
s=primary(table('load_robustness_slopes.csv',5));groups=[(reg+'\n'+q.replace('_BA','+Ba'),s[(s.region==reg)&(s.condition==q)]) for q in Q for reg in REG]
fig,ax=plt.subplots();dots(ax,groups,'abs_b_EF_peak','Absolute logEF–logpeak slope');ax.set_title('Load invariance is not a stand-alone health score')
save(fig,'A08_EF_robustness','EF load robustness','At least three usable levels and two distinct amplitudes are required. Smaller absolute slopes mean more invariant EF; this does not automatically mean lower K burden or faster recovery. Signed slopes are retained in the tables.','gK5/outputs/load_robustness_slopes.csv')
# Graded dose-response from existing new-grid outcomes, excluding zero Kir.
gr=table('graded_perturbation_profiles.csv',5);gr=gr[gr.block.eq('burden')]
for typ,xx,code,title in [('graded_mfa','mfa_lambda','A12_graded_gap','Graded movement to50% effective gap permeability'),('graded_kir','gamma','A13_graded_Kir','Additional Kir reduction: strictly nonzero range')]:
 a=gr[gr.series.eq(typ) | (gr.series.eq('main') & gr.condition.isin(['CONTROL','MFA'] if typ=='graded_mfa' else ['MFA','MFA_BA']))];fig,ax=plt.subplots()
 for reg in REG:
  h=a[a.region.eq(reg)].groupby(xx).profile_distance.median();x=.5**h.index.to_numpy() if xx=='mfa_lambda' else h.index.to_numpy()
  ax.plot(x,h.values,'o-',label=reg)
 ax.set(xlabel='Remaining effective gap fraction' if xx=='mfa_lambda' else 'Remaining Kir fraction',ylabel='Median paired burden-profile distance',title=title);ax.invert_xaxis();ax.legend()
 if xx=='gamma':ax.set_xscale('log')
 save(fig,code,title,'All twenty model cells. The MFA direction also includes the retained spatial factor and midpoint shift; a pure-gap-only comparison is supplied separately. The Kir sweep uses fractions1,.6,.3,.1,.03,.01, never zero.','gK5/outputs/graded_perturbation_profiles.csv')
r=table('state_preserving_restoration.csv',5);r=r[r.series.eq('restore')&r.load.eq(25)]
fig,ax=plt.subplots();dots(ax,[(reg+'\n'+q.replace('_BA','+Ba'),r[(r.region==reg)&(r.condition==q)]) for q in ['MFA','MFA_BA'] for reg in REG],'return_stays_5pct_s','Return and remain within5% of CONTROL amplitude (s)');ax.set_title('Restore CONTROL parameters without resetting state')
save(fig,'A14_restoration','Recovery after restoration','CONTROL preparation; intervention during30-s input; CONTROL parameters restored at offset without a state reset. Reference is the matching unperturbed trajectory. Threshold uses5% of that model CONTROL evoked amplitude. At25mM all20 return within the150-s follow-up for each intervention.','gK5/outputs/state_preserving_restoration.csv')
ref=primary(table('model_reference_recovery.csv',5));ref=ref[ref.reference.eq('absolute_amplitude')]
fig,ax=plt.subplots();labels=[];vals=[];counts=[]
for q in Q:
 for reg in REG:
  h=ref[(ref.condition==q)&(ref.region==reg)];labels.append(reg+'\n'+q.replace('_BA','+Ba'));vals.append(h.within_training_same_region_load_amplitude.mean());counts.append((int(h.within_training_same_region_load_amplitude.sum()),len(h)))
ax.bar(range(6),vals);ax.set_xticks(range(6),labels);ax.set(ylim=(0,1.16),ylabel='Fraction within reference amplitude support',title='Model-reference recovery: report extrapolation')
for i,(a,b) in enumerate(counts):ax.text(i,vals[i]+.04,f'{a}/{b}',ha='center')
save(fig,'A15_reference_support','Conditional-recovery reference support','Counts are model–load records with available recovery. Training is CONTROL-only with the entire tested model held out. These are not predictions from Kabeer healthy-animal reference fits.','gK5/outputs/model_reference_recovery.csv')
v=primary(table('model_reference_vulnerability.csv',5));v=v[v.reference.eq('absolute_amplitude')&v.support.eq('within_support_only')]
fig,ax=plt.subplots();dots(ax,[(reg+'\n'+q.replace('_BA','+Ba'),v[(v.region==reg)&(v.condition==q)]) for q in Q for reg in REG],'vulnerability','Negative slope of model-reference residual');ax.axhline(0,ls=':',lw=1);ax.set_title('Vulnerability analogue: supported amplitudes only')
save(fig,'A16_vulnerability','Model-reference vulnerability','Empty groups are not zero vulnerability. A slope requires at least three supported observations. This describes a model-CONTROL recovery relationship, not a biological disease or seizure-risk measure.','gK5/outputs/model_reference_vulnerability.csv')
pure=table('coupling_only_paired_distance.csv');pure=pure[pure.gk.eq(5)]
fig,ax=plt.subplots();groups=[]
for label,dd,col in [('Pure gap50%',pure,'six_load_burden_distance'),('Gap50% + prior spatial/gate',p[p.condition.eq('MFA')],'distance')]:
 for reg in REG:groups.append((reg+'\n'+label,dd[dd.region.eq(reg)].rename(columns={col:'value'})))
dots(ax,groups,'value','Paired six-load burden distance');ax.set_title('Isolate coupling from the retained additional changes')
save(fig,'A17_pure_gap','Pure-gap comparator','Pure-gap branch changes only Pgap to0.5. Main MFA-like branch additionally retains alpha_s factor0.866955 and midpoint shift8.888186mM. Neither mapping was selected against these K outcomes.','outputs/coupling_only_paired_distance.csv; gK5/outputs/paired_profile_displacement.csv')
sh=primary(table('sham_adjusted_six_profile_displacement.csv',5));fig,ax=plt.subplots();dots(ax,[(reg+'\n'+q.replace('_BA','+Ba'),sh[(sh.region==reg)&(sh.condition==q)]) for q in ['MFA','MFA_BA'] for reg in REG],'sham_adjusted_recovery_distance','Six-level no-input-adjusted kinetic distance');ax.set_title('Matched no-input response is a separate comparison')
save(fig,'A18_sham_adjusted','No-input-adjusted profile sensitivity','Subtracts each condition own no-input trajectory before extraction. It is not a redefinition of the raw extracellular signal or its baseline. Ruler and valid coordinates are reported in the branch outputs.','gK5/outputs/sham_adjusted_six_profile_displacement.csv')
cal=table('paired_profile_displacement.csv',5);cal=cal[cal.formulation.eq('cumulative')&cal.block.eq('burden')&cal.domain.eq('six')]
fig,ax=plt.subplots();dots(ax,[(reg+'\n'+arm+'\n'+q.replace('_BA','+Ba'),cal[(cal.region==reg)&(cal.arm==arm)&(cal.condition==q)]) for arm in ['common','calibrated'] for q in ['MFA','MFA_BA'] for reg in REG],'distance','Paired burden distance, arm-specific ruler');ax.set_title('Original calibrated input and common input remain distinct')
save(fig,'A19_protocol_sensitivity','Protocol sensitivity','The original six-current calibrated exposure uses its recorded condition timing; the common arm uses30s input and150s recovery. Each arm has its own baseline ruler. Do not compare distance magnitudes as identical physical units.','gK5/outputs/paired_profile_displacement.csv')
bp=table('baseline_matched_pair_response.csv',5);sel=json.loads((R/'gK5/outputs/baseline_pair_selection.json').read_text());fig,ax=plt.subplots()
for label,h in bp.groupby('pair_type'):ax.scatter(h.K_distance_control,h.mechanism_distance_control,s=15,alpha=.65,label=label)
ax.axvline(sel['K_upper_distance'],ls='--');ax.axhline(sel['mechanism_lower_distance'],ls=':');ax.set(xlabel='Baseline K-profile distance',ylabel='Baseline realized-mechanism distance',title=f'Declared baseline-near/mechanism-far pairs: {sel["n_selected"]}');ax.legend()
save(fig,'A20_pair_criterion','Baseline-matched pair test','The bottom-quartile K-distance AND upper-half mechanism-distance rule yields no pair here. This is a result for this twenty-model matched-input panel, not a reversal of the earlier larger voltage-based analysis.','gK5/outputs/baseline_matched_pair_response.csv; baseline_pair_selection.json')
wa=table('pharmacology_plot_waveforms.csv.gz');wa=wa[wa.gk.eq(5)&wa.load.eq(25)]
for reg,code in [('DH','A21_DH_waveforms'),('VH','A22_VH_waveforms')]:
 fig,ax=plt.subplots()
 for q in Q:
  h=wa[(wa.region==reg)&wa.condition.eq(q)].groupby('t_s').Ko
  center=h.median();ax.plot(center.index,center.values,label=Q[q]);
 ax.axvline(0,ls=':',lw=.8);ax.axvline(30,ls=':',lw=.8);ax.set(xlabel='Time from input onset (s)',ylabel='Median extracellular K (mM)',title=f'{reg}:25-mM bath, shared30-s input');ax.legend(fontsize=9)
 save(fig,code,reg+' potassium trajectories','Pointwise model medians, not an individual trajectory or biological confidence interval. Full individual curves and outputs are retained. Passive gK=5, and10% Kir remains under the combined intervention.','outputs/pharmacology_plot_waveforms.csv.gz')
# ZT empirical source and explicit mappings.
raw=pd.read_csv(R/'evidence/Coupling.csv');cent=pd.read_csv(R/'evidence/coupling_group_centers.csv')
fig,ax=plt.subplots()
for reg in REG:
 c=cent[cent.Region==reg].sort_values('Time');ax.plot(c.Time,c.geomean,'o-',label=reg+' geometric mean')
 for z in ZT:
  a=raw[(raw.Region==reg)&raw.Time.eq(z)].Count.to_numpy();ax.scatter(z+np.linspace(-.15,.15,len(a)),a,s=12,alpha=.45)
ax.set(xticks=ZT,xlabel='Zeitgeber sampling time',ylabel='Biocytin-coupled cells',title='Author-deposited dye-coupling observations');ax.legend()
save(fig,'Z01_coupling_data','Source observations for the ZT counterfactual','Descriptive geometric means of69 deposited records, not a refit of the paper Bayesian model and not an inferred animal sample size. Each regional mean is divided by its own ZT3 mean to define the mapping.','evidence/Coupling.csv; evidence/coupling_group_centers.csv')
z=table('ZT_features.csv');zp=z[z.gk.eq(5)&z.formulation.eq('cumulative')&z.mapping.eq('dye_to_Pgap')&z.series.eq('ZT')&z.load.gt(0)]
hi=zp[zp.load.eq(25)].copy();MARK={3:'o',8:'^',15:'s'}
fig=plt.figure();ax=fig.add_subplot(111,projection='3d')
for mid in IDS:
 h=hi[hi.mid.eq(mid)].sort_values('ZT');line,=ax.plot(h.baseline,h.absolute_peak,h.phi,linestyle='-' if mid.startswith('D') else '--',lw=1,alpha=.85)
 for _,row in h.iterrows():ax.scatter(row.baseline,row.absolute_peak,row.phi,marker=MARK[row.ZT],s=23,color=line.get_color())
 if mid in ['D1','D2','D3','V1']:ax.text(h.baseline.iloc[0],h.absolute_peak.iloc[0],h.phi.iloc[0],mid,fontsize=8)
ax.set(xlabel='Pre-input K (mM)',ylabel='Peak K (mM)',zlabel='log(EF)',title='Twenty fixed model trajectories through ZT-associated states');ax.view_init(elev=22,azim=-52)
ax.legend(handles=[Line2D([0],[0],marker=MARK[t],linestyle='',label='ZT'+str(t)) for t in ZT],loc='upper left',fontsize=8)
save(fig,'Z02_3D_kinetics','Three-dimensional potassium-response geometry','One line links the same model implementation at three independently prepared static parameter states. Circle:ZT3; triangle:ZT8; square:ZT15. Input25mM for30s. Lines are guides, not a simulated circadian oscillator. Passive gK=5.','outputs/ZT_features.csv',True)
fig=plt.figure();ax=fig.add_subplot(111,projection='3d')
for mid in IDS:
 h=hi[hi.mid.eq(mid)].sort_values('ZT');ax.plot(np.log10(h.Pkgap),np.log10(h.gkir),np.log10(h.alpha1_over_alpha2),lw=.8,alpha=.55)
a=ax.scatter(np.log10(hi.Pkgap),np.log10(hi.gkir),np.log10(hi.alpha1_over_alpha2),c=hi.phi,s=30);fig.colorbar(a,ax=ax,shrink=.62,pad=.14,label='log(EF),25-mM input')
ax.set(xlabel='log10 effective Pgap',ylabel='log10 Kir coefficient',zlabel='log10 alpha1/alpha2',title='Parameter positions: coupling changes, functional Kir fixed');ax.view_init(22,-58)
save(fig,'Z03_3D_parameters','Three-dimensional mechanism projection','The primary hypothesis maps dye-count ratios to Pgap only. Kir, conversion ratio and gate remain fixed. Colour is the simulated EF consequence, not a measured molecular property.','outputs/ZT_features.csv',True)
w=table('ZT_plot_waveforms.csv.gz');w=w[w.mapping.eq('dye_to_Pgap')&w.load.eq(25)]
for reg,code in [('DH','Z04_DH_time_ZT'),('VH','Z05_VH_time_ZT')]:
 fig=plt.figure();ax=fig.add_subplot(111,projection='3d')
 for state in ZT:
  hh=w[(w.region==reg)&w.ZT.eq(state)].groupby('t_s').Ko;h=hh.median();line,=ax.plot(h.index,np.full(len(h),state),h.values,lw=2,label='ZT'+str(state))
  for quant in [.25,.75]:
   v=hh.quantile(quant);ax.plot(v.index,np.full(len(v),state),v.values,linestyle=':',lw=.8,alpha=.6,color=line.get_color())
 ax.set(xlabel='Time from input onset (s)',ylabel='ZT-associated state',zlabel='Median K (mM)',yticks=ZT,title=reg+': matched input at all three states');ax.view_init(24,-58);ax.legend(fontsize=9)
 save(fig,code,reg+' K traces across ZT states','Solid lines: pointwise model medians. Dotted lines: model interquartile ranges, not animal uncertainty. The source turns on at0 and off at30s; observation ends180s after onset. Each ZT is a separate20-s preparation with altered Pgap, not a longitudinal data fit.','outputs/ZT_plot_waveforms.csv.gz',True)
for f,label,code in [('baseline','Pre-input local K (mM)','Z06_baseline'),('end','K at180s after onset (mM)','Z07_endpoint'),('absolute_peak','Peak K (mM)','Z08_peak'),('t1e','Direct post-input t1/e (s)','Z09_recovery'),('EF','EF = accumulation / clearance','Z10_EF')]:
 fig,ax=plt.subplots()
 for reg in REG:
  h=hi[hi.region==reg].groupby('ZT')[f];m=h.median();lo=h.quantile(.25);up=h.quantile(.75);ax.errorbar(m.index,m.values,yerr=[m-lo,up-m],fmt='o-',capsize=4,label=reg)
 ax.set(xticks=ZT,xlabel='Zeitgeber-associated parameter state',ylabel=label,title=label+':25-mM matched input');ax.legend()
 save(fig,code,label+' across states','Median and model interquartile range, not an animal confidence interval. These are consequences of the assumed dye-to-Pgap mapping. Nominal reservoir baseline remains4.8mM; pre-input local K reflects the finite model preparation.','outputs/ZT_features.csv')
fig,ax=plt.subplots();a=zp.pivot(index='mid',columns=['ZT','load'],values='phi').reindex(index=IDS,columns=pd.MultiIndex.from_product([ZT,LOADS]));im=ax.imshow(np.ma.masked_invalid(a),aspect='auto');ax.set_yticks(range(20),IDS);ax.set_xticks(range(18),[str(l) for t in ZT for l in LOADS],rotation=90);ax.set(xlabel='Bath level(mM): ZT3 block | ZT8 block | ZT15 block',title='All model EF profiles: missing crossings remain masked');ax.axvline(5.5,ls=':',lw=1);ax.axvline(11.5,ls=':',lw=1);ax.axhline(11.5,ls=':',lw=1);fig.colorbar(im,ax=ax,label='log(EF)')
save(fig,'Z11_EF_heatmap','ZT and loading EF atlas','Rows keep the same fixed model order across all states. Masked entries are undefined EF, not zero-valued balance. Source coupling changes are applied before preparation.','outputs/ZT_features.csv')
# Mapping ambiguity is a scientific sensitivity, not an optional aesthetic.
zd=table('ZT_paired_profile_distance.csv');zd=zd[zd.gk.eq(5)&zd.formulation.eq('cumulative')&zd.block.eq('burden')&zd.domain.eq('six')&zd.ZT.eq(15)]
fig,ax=plt.subplots();groups=[]
for mp,label in [('dye_to_Pgap','Pgap'),('dye_to_Pgap_sqrt','sqrt Pgap'),('dye_to_alphaS','alpha_s')]:
 for reg in REG:groups.append((reg+'\n'+label,zd[(zd.mapping==mp)&(zd.region==reg)]))
dots(ax,groups,'distance_from_ZT3','Whole-cell distance from same-model ZT3');ax.set_yscale('symlog',linthresh=.001);ax.set_title('Where the dye-coupling ratio is mapped changes the prediction')
save(fig,'Z12_mapping_sensitivity','Effective-parameter mapping sensitivity','The same raw ratios act on Pgap, on its square-root response, or on spatial conversion alpha_s alone. No direct electrical permeability was measured by the dye assay. These are separately labelled model hypotheses.','outputs/ZT_paired_profile_distance.csv')
prep=z[z.gk.eq(5)&z.formulation.eq('cumulative')&z.mapping.eq('dye_to_Pgap')&z.load.eq(25)&z.prep_s.isin([20,300])]
fig,ax=plt.subplots()
for reg in REG:
 for ps in [20,300]:
  h=prep[(prep.region==reg)&prep.prep_s.eq(ps)].groupby('ZT').baseline.median();ax.plot(h.index,h.values,'o-',label=f'{reg}, preparation{ps}s')
ax.set(xticks=ZT,xlabel='ZT-associated state',ylabel='Pre-input K (mM)',title='Preparation length changes the meaning of baseline');ax.legend(fontsize=9)
save(fig,'Z13_preparation','Baseline preparation sensitivity','20s and300s are both explicit initialization protocols. Neither is automatically an equilibrium or a measured circadian resting potassium concentration. Nominal reservoir concentration is unchanged.','outputs/ZT_features.csv')
pro=z[z.gk.eq(5)&z.formulation.eq('cumulative')&z.ZT.eq(15)&z.load.eq(25)&z.prep_s.eq(20)&z.mapping.isin(['dye_to_Pgap','protein_proxy_ZT15'])]
fig,ax=plt.subplots()
for reg in REG:
 a=pro[pro.region.eq(reg)].pivot(index='mid',columns='mapping',values='absolute_peak');ax.scatter(a.dye_to_Pgap,a.protein_proxy_ZT15,label=reg,s=30)
lim=[pro.absolute_peak.min()-.1,pro.absolute_peak.max()+.1];ax.plot(lim,lim,ls=':');ax.set(xlabel='ZT15: functional Kir fixed; peak (mM)',ylabel='ZT15: VH Kir x1.274; peak (mM)',title='Protein-to-function proxy is a separate endpoint sensitivity');ax.legend()
save(fig,'Z14_protein_proxy','Protein-to-function sensitivity','Only atZT15: the reported27.4% VH normalized protein increase is hypothetically applied to gKir. The primary mapping holds functional Kir fixed because the paper did not detect a temporal current effect. No ZT8 protein factor is invented.','outputs/ZT_features.csv; Kiani et al. sections3.2.2.3 and3.2.3')
for reg,code in [('DH','Z15_DH_EF_surface'),('VH','Z16_VH_EF_surface')]:
 fig=plt.figure();ax=fig.add_subplot(111,projection='3d')
 for state in ZT:
  h=zp[(zp.region==reg)&zp.ZT.eq(state)].groupby('load').phi.median();ax.plot(h.index,np.full(len(h),state),h.values,'o-',label='ZT'+str(state))
 ax.set(xlabel='Bath during pulse (mM)',ylabel='ZT-associated state',zlabel='Median log(EF)',yticks=ZT,title=reg+': loading changes within each state');ax.view_init(24,-56);ax.legend(fontsize=8)
 save(fig,code,reg+' EF loading trajectories','No interpolated continuous surface is claimed. The lines connect the six tested levels within each of three static states. Cell-level missingness and valid counts are exported.','outputs/ZT_features.csv',True)
fc=table('ZT_formulation_comparison.csv');fc=fc[fc.gk.eq(5)&fc.load.gt(0)];fig,ax=plt.subplots()
for state in ZT:
 h=fc[fc.ZT.eq(state)].groupby('load').max_Ko_difference_mM.max();ax.plot(h.index,h.values,'o-',label='ZT'+str(state))
ax.set(xlabel='Bath during pulse (mM)',ylabel='Maximum cumulative–generic K difference (mM)',title='Memory-formulation sensitivity over the same short protocol');ax.legend()
save(fig,'Z17_formulation','Cumulative versus generic sensitivity','Maximum difference over the full saved trace, across models at each load. Generic uses7200s memory. This is protocol-specific and not a global equivalence statement.','outputs/ZT_formulation_comparison.csv')
(F/'figure_manifest.json').write_text(json.dumps(M,indent=2));pd.DataFrame(M).to_csv(F/'figure_manifest.csv',index=False)
print('Created',len(M),'independent plots from saved tables. No simulations run.')
