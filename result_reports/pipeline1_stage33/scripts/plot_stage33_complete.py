#!/usr/bin/env python3
"""Read-only Stage-3.3 report figure suite.

Uses saved tables, never imports the ODE runtime, never changes acceptance or
operator ranking, and never synthesizes voltage traces from kinetic features.
Large Stage-3.3.7 caches are not required. Missing analyses are inventoried.
"""
from __future__ import annotations
import argparse, hashlib, html, json, re, sys, textwrap
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

CURRENTS=[50,75,100,125,150,175]
FEATURES=['peak_depolarization_mV','rise_slope_mV_per_s','rise_tau_s','plateau_slope_mV_per_s','decay_slope_mV_per_s','decay_tau_s','undershoot_magnitude_mV']
LABELS={'peak_depolarization_mV':'Peak depolarization (mV)','rise_slope_mV_per_s':'Rise slope (mV/s)','rise_tau_s':'Rise time constant (s)','plateau_slope_mV_per_s':'Plateau slope (mV/s)','decay_slope_mV_per_s':'Decay slope (mV/s)','decay_tau_s':'Decay time constant (s)','undershoot_magnitude_mV':'Undershoot magnitude (mV)'}
PARAMS=['Pkgap_factor','alpha_s_factor','rho_alpha_factor','gate_midpoint_shift_mM','gate_slope_factor','gki_factor']
CONTRASTS=['CONTROL_to_MFA','CONTROL_to_BARIUM','MFA_to_BARIUM']
COMP=['delta_DH','delta_VH','delta_DH_minus_VH']
VERSION='stage33-report-atlas-1.0'

def read(p):
    try:return pd.read_csv(p,low_memory=False)
    except pd.errors.EmptyDataError:return pd.DataFrame()
def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()
def boolean(x):
    if pd.api.types.is_bool_dtype(x):return x.fillna(False)
    return x.astype(str).str.lower().isin(['true','1','1.0'])
def require(x,msg):
    if not x:raise ValueError(msg)
def nice(s):return str(s).replace('BARIUM','MFA+Ba').replace('_SAMPLED_APPROXIMATE',' (sampled)').replace('CONTROL_to_','C→').replace('MFA_to_','MFA→').replace('_',' ')
def slug(s):return re.sub(r'[^A-Za-z0-9.-]+','_',str(s)).strip('_')[:100]
def wrapped(x,n=38):return '\n'.join(textwrap.wrap(str(x),n))

class Suite:
    def __init__(self,a):
        self.a=a;self.root=Path(a.stage337).expanduser().resolve(strict=True);self.out=Path(a.output).expanduser().resolve()
        require(self.out!=self.root and self.root not in self.out.parents,'Use a separate report directory, not inside frozen Stage337 outputs.')
        self.out.mkdir(parents=True,exist_ok=True)
        for d in ['figures','tables','plot_data']: (self.out/d).mkdir(exist_ok=True)
        self.figures=[];self.availability=[];self.sources={};self.stats={};self.counter={}
        plt.rcParams.update({'font.size':10,'axes.titlesize':12,'axes.labelsize':10,'legend.fontsize':8,'figure.dpi':110,'savefig.dpi':170,'svg.fonttype':'none','pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
        self.s=self.load('sources_frozen.csv');self.b=self.load('baseline_canonical.csv.gz');self.e=self.load('experimental_cells.csv.gz')
        self.t=self.load('experimental_signature_targets.csv');self.rad=self.load('acceptance_radii.csv')
        self.h=self.load('hypothesis_summary.csv');self.alt=self.load('signature_compatible_alternatives.csv')
        self.f=self.load('finalist_current_rows.csv.gz');self.ev=self.load('finalist_source_evidence.csv')
        self.alias={};ids=[]
        for region in ['DH','VH']:
            for i,sid in enumerate(sorted(self.s.loc[self.s.r.eq(region),'sid'].astype(str)),1):self.alias[sid]=f'{region}{i:02d}';ids.append(sid)
        self.ids=ids
        self.cids={cid:f'C{i:03d}' for i,cid in enumerate(sorted(self.f.candidate_id.unique()),1)}
        self.table('source_aliases',pd.DataFrame([{'alias':self.alias[k],'sid':k} for k in ids]))
        self.table('candidate_aliases',pd.DataFrame([{'alias':v,'candidate_id':k} for k,v in self.cids.items()]))
        require(len(self.s)==20 and self.s.sid.nunique()==20,'Unexpected primary source panel; inspect rather than silently adapting.')
        require(not self.b.duplicated(['sid','current']).any() and self.b.groupby('sid').current.nunique().eq(6).all(),'Malformed frozen CONTROL panel')
        require(not self.f.duplicated(['candidate_id','sid','current']).any(),'Duplicate finalist rows')
    def load(self,name):
        p=self.root/name;require(p.exists(),f'Missing required Stage337 table {p}')
        self.sources[name]=dict(path=str(p),sha256=sha(p),bytes=p.stat().st_size)
        return read(p)
    def table(self,name,d):
        d.to_csv(self.out/'tables'/f'{name}.csv',index=False);return d
    def panel(self,title,xlabel='',ylabel='',size=(8.2,5.1)):
        fig,ax=plt.subplots(figsize=size);ax.set(title=title,xlabel=xlabel,ylabel=ylabel);return fig,ax
    def save(self,fig,section,name,title,inputs,note,data=None,status='GENERATED_FROM_TABLES'):
        key=section+'/'+name;p=self.out/'figures'/section;p.mkdir(exist_ok=True)
        fig.tight_layout()
        for fmt in self.a.formats:fig.savefig(p/f'{name}.{fmt}',bbox_inches='tight',metadata={'Creator':VERSION} if fmt=='pdf' else None)
        plt.close(fig)
        rel='figures/'+key
        self.figures.append(dict(figure_id=key,section=section,title=title,source_tables='; '.join(inputs),interpretation=note,status=status,
            png=rel+'.png',pdf=rel+'.pdf' if 'pdf' in self.a.formats else '',svg=rel+'.svg' if 'svg' in self.a.formats else '',sha256=sha(self.out/(rel+'.png'))))
        if data is not None:
            q=self.out/'plot_data'/section;q.mkdir(exist_ok=True);data.to_csv(q/f'{name}.csv',index=False)
        if len(self.figures)%40==0:pd.DataFrame(self.figures).to_csv(self.out/'figure_manifest_partial.csv',index=False)
        if len(self.figures)%40==0:print(f'  {len(self.figures)} figures',flush=True)
    def heat(self,mat,title,cbar='Value',vmin=None,vmax=None,annotate=False,size=None):
        if size is None:size=(8.4,max(4.2,min(11,.32*len(mat)+1.9)))
        fig,ax=self.panel(title,size=size)
        ar=mat.to_numpy(float);im=ax.imshow(np.ma.masked_invalid(ar),aspect='auto',vmin=vmin,vmax=vmax)
        ax.set_xticks(np.arange(len(mat.columns)),[wrapped(x,20) for x in mat.columns],rotation=35,ha='right')
        ax.set_yticks(np.arange(len(mat.index)),[str(x) for x in mat.index]);fig.colorbar(im,ax=ax,label=cbar)
        if annotate and ar.size<=160:
            for i in range(ar.shape[0]):
                for j in range(ar.shape[1]):
                    if np.isfinite(ar[i,j]):ax.text(j,i,f'{ar[i,j]:g}',ha='center',va='center',fontsize=8)
        return fig
    def status(self,stage,available,details,required=''):
        self.availability.append(dict(stage=stage,available=available,details=details,required_to_complete=required))
    def observations(self):
        sec='01_observation_layer';src=['experimental_cells.csv.gz']
        counts=self.e.groupby(['q','r']).cell.nunique().unstack().reindex(['CONTROL','MFA','BARIUM'])
        fig,ax=self.panel('Experimental cells: independent condition groups',ylabel='Recorded cells')
        x=np.arange(3)
        for j,region in enumerate(['DH','VH']):ax.bar(x+(j-.5)*.34,counts[region],.34,label=region)
        ax.set_xticks(x,['CONTROL','MFA','MFA+Ba']);ax.legend();ax.yaxis.set_major_locator(MaxNLocator(integer=True))
        self.save(fig,sec,'cell_counts','Experimental group composition',src,'37 cell files and 222 sweeps; file-level units as analyzed. Animal-level independence requires an animal/slice ledger.',counts.reset_index())
        for feat in FEATURES:
            summ=self.e.groupby(['q','r','current'])[feat].agg(['mean','std','count']).reset_index()
            fig,ax=self.panel('Experimental profile: '+LABELS[feat], 'Pump current (nA)',LABELS[feat])
            for (q,region),g in summ.groupby(['q','r'],sort=False):ax.errorbar(g.current,g['mean'],yerr=g['std'],marker='o',capsize=2,label=f'{nice(q)}–{region}',linestyle='--' if region=='VH' else '-')
            ax.set_xticks(CURRENTS);ax.legend(ncol=2)
            self.save(fig,sec,'experimental_'+feat,'Experimental '+LABELS[feat],src,'Mean ± between-cell SD. Six sweeps from one cell are repeated observations; conditions are independent groups.',summ)
        # Complete profile within-cell differences, not pseudo-paired experimental drug response.
        slopes=[];x=np.arange(1,7)-3.5
        for (q,region,cell),g in self.e.groupby(['q','r','cell']):
            g=g.sort_values('current');require(len(g)==6,'Incomplete experimental cell')
            slopes.append(dict(condition=q,region=region,cell=cell,peak_slope=float(g.peak_depolarization_mV.to_numpy()@x/17.5)))
        sl=pd.DataFrame(slopes);self.table('experimental_cell_peak_slopes',sl)
        fig,ax=self.panel('Peak-depolarization loading slope: each experimental cell',ylabel='mV per sweep (25 nA step)')
        groups=[(q,rr) for q in ['CONTROL','MFA','BARIUM'] for rr in ['DH','VH']]
        for i,(q,rr) in enumerate(groups):
            v=sl.loc[sl.condition.eq(q)&sl.region.eq(rr),'peak_slope'].to_numpy();ax.scatter(i+np.linspace(-.12,.12,len(v)),v);ax.plot([i-.2,i+.2],[v.mean()]*2,linewidth=2)
        ax.set_xticks(range(6),[nice(q)+'\n'+rr for q,rr in groups]);self.save(fig,sec,'cell_peak_slopes','Cell-wise peak loading slopes',src,'Points are per-cell OLS slopes across six sweeps. Horizontal segments are cell means. Not voltage time-domain rise slopes.',sl)
        # An empirical radius is not necessarily greater than the fixed radius.
        scopes=self.rad[(self.rad.condition.eq('CONTROL')&self.rad.region.eq('POOLED'))|(~self.rad.condition.eq('CONTROL')&self.rad.region.isin(['DH','VH']))]
        fig,ax=self.panel('Fixed and empirical acceptance radii','Pump current (nA)','Mahalanobis radius')
        ax.axhline(float(scopes.strict_radius.iloc[0]),linestyle='--',label='Fixed seven-feature radius')
        for (q,rr),g in scopes.groupby(['condition','region']):ax.plot(g.current_na,g.predictive_radius,marker='o',label=f'{nice(q)}–{rr}')
        ax.set_xticks(CURRENTS);ax.legend(ncol=2)
        self.save(fig,sec,'acceptance_radii','Acceptance radii by experimental scope',['acceptance_radii.csv'],'Radii are saved pipeline values. Empirical CV compatibility is a separate criterion, not a universally looser or exactly calibrated 95% guarantee.',scopes)
        d=scopes.copy();d['scope']=d.condition.map(nice)+' '+d.region
        fig=self.heat(d.pivot(index='scope',columns='current_na',values='predictive_radius')/d.strict_radius.iloc[0],'Empirical / fixed acceptance radius',cbar='Radius ratio',annotate=False)
        self.save(fig,sec,'radius_ratios','Scope-specific radius ratios',['acceptance_radii.csv'],'Ratios below one show that strict and empirical acceptance sets are not universally nested.',d)
        missing=self.e.groupby(['q','r'])[FEATURES].agg(lambda v:v.isna().sum());fig=self.heat(missing,'Missing primary experimental features','Missing sweep values',annotate=True)
        self.save(fig,sec,'experimental_missingness','Experimental primary-feature completeness',src,'Primary seven-feature completeness only; discontinued plateau-level signatures are not substituted.',missing.reset_index())
        self.status('Experimental observation layer',True,'37-cell frozen feature table and 54 saved radius entries.')
    def sources_and_stimulation(self):
        s=self.s.copy();sec='02_sources';src=['sources_frozen.csv']
        s['alias']=s.sid.map(self.alias)
        composition=s.groupby(['r','source_origin']).size().unstack(fill_value=0)
        fig,ax=self.panel('Realized strict-Core source population',ylabel='Intrinsic sources')
        x=np.arange(len(composition));bottom=np.zeros(len(composition))
        for col in composition:
            ax.bar(x,composition[col],bottom=bottom,label=col.replace('stage31_mechanism_directed_synthesis','Stage 3.1 synthesis').replace('stage33_dh_synthesis','Stage 3.3 DH synthesis').replace('current_robust_CONTROL_ensemble','Original robust CONTROL'));bottom+=composition[col]
        ax.set_xticks(x,composition.index);ax.legend();ax.yaxis.set_major_locator(MaxNLocator(integer=True))
        self.save(fig,sec,'composition','Realized-Core source origins',src,'Twelve DH and eight VH intrinsic sources. This is a designed model ensemble, not estimated biological prevalence.',composition.reset_index())
        self.stats['source_counts']=s.r.value_counts().to_dict();self.stats['origins']=s.groupby(['r','source_origin']).size().to_dict().__str__()
        # Do not confuse retained origin metadata with new/current source effective coordinates.
        params=pd.DataFrame({'sid':s.sid,'r':s.r,'alias':s.alias,'gKir':s.gki,'Pkgap_recomputed':s.pk*s.d,'rho_recomputed':s['gs']/s['gt'],'gate_midpoint_native':s.zth,'gate_slope_native':s.zs})
        self.table('intrinsic_coordinates_recomputed',params)
        mismatch=pd.DataFrame({'sid':s.sid,'r':s.r,'stored_Pkgap':s.Pkgap,'recomputed_d_times_pk':s.pk*s.d,'stored_effective_gki':s.effective_gki,'primitive_gki':s.gki})
        mismatch['Pkgap_metadata_matches']=np.isclose(mismatch.stored_Pkgap,mismatch.recomputed_d_times_pk,rtol=1e-6,atol=0)
        mismatch['gki_metadata_matches']=np.isclose(mismatch.stored_effective_gki,mismatch.primitive_gki,rtol=1e-6,atol=0)
        self.table('source_derived_metadata_audit',mismatch)
        for col in ['gKir','Pkgap_recomputed','rho_recomputed','gate_midpoint_native','gate_slope_native']:
            fig,ax=self.panel('Frozen source coordinate: '+col,ylabel=col)
            for i,region in enumerate(['DH','VH']):
                g=params.loc[params.r.eq(region),col].dropna();ax.scatter(i+np.linspace(-.14,.14,len(g)),g,s=28,label=region);ax.plot([i-.23,i+.23],[g.median()]*2,linewidth=2)
            if col in ['gKir','Pkgap_recomputed','rho_recomputed','gate_slope_native']:ax.set_yscale('log')
            ax.set_xticks([0,1],['DH','VH'])
            self.save(fig,sec,col,'Source coordinate '+col,src,'Reconstructed from current primitive fields, not potentially inherited effective_* columns. No parameter-distance exclusion is introduced.',params[['sid','r',col]])
        fig,ax=self.panel('Kir versus gap-permeability coordinate','d × pk (recomputed)','Primitive gKir')
        for rr,g in params.groupby('r'):ax.scatter(g.Pkgap_recomputed,g.gKir,label=rr)
        ax.set_xscale('log');ax.set_yscale('log');ax.legend()
        self.save(fig,sec,'parameter_plane','Source parameter plane',src,'Intrinsic parameter coordinates are not direct channel abundance measurements.',params)
        cols=['independent_best_n_currents_accepted','regularized_path_n_currents_accepted','profile_mechanism_consistency_count','profile_structural_pass_count']
        m=s.set_index('alias')[cols].reindex([self.alias[x] for x in self.ids]);m.columns=['Independent best','Regularized CONTROL','Mechanism consistent','Structural pass']
        fig=self.heat(m,'Same intrinsic source across six currents','Current count',0,6,True)
        self.save(fig,sec,'qualification_matrix','Retained-source qualification counts',src,'All retained sources pass six regularized CONTROL and structural tests. Nineteen have six mechanism-consistent currents; one has five. Counts describe retained sources, not enrichment yield.',m.reset_index())
        gates=s.set_index('alias')[['dh_high_current_gate_retention_count','vh_low_current_gate_recruitment_count']].reindex(m.index);gates.columns=['DH high-current challenge','VH low-current challenge']
        fig=self.heat(gates,'Phenotype-specific recruitment challenges','Challenge currents passed',0,2,True)
        self.save(fig,sec,'gate_challenge_counts','Gate-policy challenge counts',src,'Only the phenotype-relevant challenge is required. The zero in the other column is not a failure.',gates.reset_index())
        states=['stable_nonzero_flux_NESS','stable_zero_throughput_equilibrium','unstable_or_unresolved'];mat=pd.DataFrame({state:s.profile_equilibrium_types.fillna('').str.split(',').map(lambda x:int(state in x)).to_numpy() for state in states},index=s.alias).reindex(m.index)
        fig=self.heat(mat,'Sustained-state classes represented within each source','Class present at ≥1 current',0,1,True)
        self.save(fig,sec,'sustained_state_membership','Sustained-state class membership',src,'Multi-label records: a source can occupy more than one sustained-state class across currents. Finite-pulse structural robustness is not equivalent to stable NESS at every current.',mat.reset_index())
        origins=s[['sid','r','current_na','origin_current_na','parent_configuration_id']].copy();origins['origin_current_reported']=pd.to_numeric(origins.origin_current_na,errors='coerce')
        # Where the dedicated provenance field is absent, do not silently infer it from current_na.
        tab=origins.assign(origin=origins.origin_current_reported.astype('Int64').astype(str).replace('<NA>','Unspecified')).groupby(['origin','r']).size().unstack(fill_value=0)
        fig,ax=self.panel('Origin-current provenance in the frozen manifest',ylabel='Sources')
        tab.plot.bar(ax=ax,rot=0);ax.set_title('Origin-current provenance in the frozen manifest');ax.set_ylabel('Sources')
        self.save(fig,sec,'origin_current','Origin-current provenance',src,'Missing VH origin_current_na is displayed as unspecified rather than silently inferred from inherited current metadata.',tab.reset_index())
        par=s.groupby(['r','parent_configuration_id']).size().reset_index(name='n_sources');par['label']=[f'{rr} parent {i+1}' for i,rr in enumerate(par.r)]
        fig,ax=self.panel('Source counts per recorded parent','Sources','Recorded parent',size=(8.2,6.2));ax.barh(par.label,par.n_sources);ax.xaxis.set_major_locator(MaxNLocator(integer=True))
        self.save(fig,sec,'parent_counts','Recorded parent diversity',src,'Parent IDs are computational provenance. Same-parent sources remain included; VH synthetic IDs may be self-references rather than original experimental lineages.',par)
        self.stats['source_profile_equilibrium']=s.groupby(['r','profile_equilibrium_types']).size().reset_index(name='n').to_dict('records')
        self.status('3.3 source freeze',True,'20 retained-source records with qualification counts; all-candidate attrition tables not supplied.')
        self.status('3.3 enrichment and excluded-source attrition',False,'Retained records cannot reconstruct search yield or exclusion denominators.','stage33_*enrichment*; stage33_source_multicurrent_qualification_full.csv; source-freeze coverage tables')
        sec='03_stimulation';src=['baseline_canonical.csv.gz']
        for col,label in [('Kbath_middle_mM','Effective bath potassium (mM)'),('epsilon_effective_stim','Effective stimulation exchange')]:
            for rr,g in self.b.groupby('r'):
                fig,ax=self.panel(f'Frozen CONTROL stimulation profile: {rr}','Pump current (nA)',label)
                for sid,h in g.groupby('sid'):ax.plot(h.current,h[col],marker='o',alpha=.65,label=self.alias[sid])
                ax.set_xticks(CURRENTS);ax.legend(ncol=3)
                self.save(fig,sec,col+'_'+rr,'Frozen input profile '+label+' '+rr,src,'Calibrated under CONTROL only. These source-specific profiles must not be retuned during pharmacology.',g[['sid','r','current',col]])
        for feat in FEATURES:
            fig,ax=self.panel('CONTROL model ensemble: '+LABELS[feat],'Pump current (nA)',LABELS[feat])
            ce=self.e.loc[self.e.q.eq('CONTROL')].groupby('current')[feat].agg(['mean','std'])
            ax.errorbar(ce.index,ce['mean'],yerr=ce['std'],linestyle=':',capsize=3,label='Pooled experimental mean ± SD')
            for rr,g in self.b.groupby('r'):
                gg=g.groupby('current')[feat];med=gg.median();lo=gg.min();hi=gg.max();line,=ax.plot(med.index,med,label=f'{rr} source median',marker='o');ax.fill_between(med.index,lo,hi,alpha=.12,color=line.get_color())
            ax.set_xticks(CURRENTS);ax.legend()
            self.save(fig,sec,'baseline_'+feat,'Whole-cell CONTROL '+LABELS[feat],src+['experimental_cells.csv.gz'],'Model bands show the finite ensemble range, not population confidence intervals; experimental bars are SD, not multivariate acceptance.',self.b[['sid','r','current',feat]])
        self.status('3.3 regularized stimulation paths',True,'120 frozen profile points. The rejected 5×5 grids and independent-best node costs are unavailable.')
    def profile_targets(self):
        sec='04_peak_signatures'
        for contrast in CONTRASTS:
            tt=self.t.loc[self.t.feature.eq('peak_depolarization_mV')&self.t.contrast.eq(contrast)].set_index('component').reindex(COMP)
            fig,ax=self.panel('Experimental peak signature: '+nice(contrast),ylabel='Change in peak loading slope (mV/sweep)')
            ax.errorbar(np.arange(3),tt.estimate,yerr=np.vstack([tt.estimate-tt.bootstrap_ci_low,tt.bootstrap_ci_high-tt.estimate]),fmt='o',capsize=5)
            ax.set_xticks(range(3),['DH change','VH change','DH minus VH change']);ax.axhline(0,linestyle=':',linewidth=1)
            self.save(fig,sec,'target_'+contrast,'Experimental '+nice(contrast)+' peak signature',['experimental_signature_targets.csv'],'Frozen GEE point estimates and whole-cell bootstrap 95% intervals. CONTROL and drug cells are independent; changes are population contrasts, not paired experimental cells.',tt.reset_index())
        bootfile=self.root/'experimental_bootstrap.npz'
        if bootfile.exists():
            z=np.load(bootfile);groups=[tuple(x) for x in z['groups']];fi=list(z['features']).index('peak_depolarization_mV')
            for a,bb in [('CONTROL','MFA'),('CONTROL','BARIUM'),('MFA','BARIUM')]:
                bd=z['slopes'][:,groups.index((bb,'DH')),fi]-z['slopes'][:,groups.index((a,'DH')),fi]
                bv=z['slopes'][:,groups.index((bb,'VH')),fi]-z['slopes'][:,groups.index((a,'VH')),fi]
                dd=pd.DataFrame({'DH_shift':bd,'VH_shift':bv,'DD_shift':bd-bv})
                fig,ax=self.panel('Joint experimental bootstrap: '+nice(a+'_to_'+bb),'DH peak-slope change','VH peak-slope change')
                ax.scatter(bd,bv,s=5,alpha=.22,rasterized=True);ax.axhline(0,linestyle=':',linewidth=.7);ax.axvline(0,linestyle=':',linewidth=.7)
                self.save(fig,sec,'bootstrap_'+a+'_to_'+bb,'Joint bootstrap '+a+' to '+bb,['experimental_bootstrap.npz'],'2,000 cell-resampling draws. Their spread estimates sampling uncertainty; draws are not additional animals.',dd)
        self.status('3.3.7 peak-signature targets',True,'Full-cohort frozen GEE estimates and 2,000-draw bootstrap available.')
    def sampling_and_operators(self):
        sec='05_operator_search';audit=json.loads((self.root/'scan_audit.json').read_text());aa=pd.DataFrame(audit)
        totals=aa.groupby('dataset')[['input_rows','n_points','n_profiles','n_failed_simulations','strict_distance_discrepancies']].sum().reset_index()
        self.table('saved_simulation_inventory',totals);self.stats['simulations']=totals.to_dict('records')
        fig,ax=self.panel('Saved model evaluations available for retrospective analysis',ylabel='Source × current predictions (log scale)')
        ax.bar(totals.dataset,totals.input_rows);ax.set_yscale('log');ax.tick_params(axis='x',rotation=20)
        self.save(fig,sec,'computation_inventory','Available calculation inventory',['scan_audit.json'],'Sums count table rows, including separate datasets that may reuse points. These are not biological sample sizes.',totals)
        pts={name:self.load(name+'_point_regions.csv.gz') for name in ['convergence','pilot','mfa_ray','old_mfa']}
        reach=[]
        for ds,p in pts.items():
            for (q,rr,fam),g in p.groupby(['q','r','family']):
                target=self.t.loc[self.t.feature.eq('peak_depolarization_mV')&self.t.contrast.eq('CONTROL_to_'+q)&self.t.component.eq('delta_'+rr)].iloc[0]
                vv=g.delta_peak_depolarization_mV
                reach.append(dict(dataset=ds,condition=q,region=rr,family=fam,n_points=len(g),minimum=vv.min(),maximum=vv.max(),target_low=target.bootstrap_ci_low,target_high=target.bootstrap_ci_high,n_within_target=int(vv.between(target.bootstrap_ci_low,target.bootstrap_ci_high).sum())))
        reach=pd.DataFrame(reach);self.table('all_point_reachability',reach)
        for ds in ['convergence','pilot']:
            p=pts[ds]
            for q in ['MFA','BARIUM']:
                g=p.loc[p.q.eq(q)];families=sorted(g.family.unique());labs=[x.replace('_x_',' × ') for x in families]
                for lane in ['strict','predictive']:
                    z=g.groupby(['family','r'])[lane+'_ge6'].max().unstack().reindex(families)
                    fig,ax=self.panel(f'{ds}: {nice(q)} best regional 6/6 coverage','Fraction of sources','Family',size=(9,5.4))
                    y=np.arange(len(z))
                    for j,rr in enumerate(['DH','VH']):ax.barh(y+(j-.5)*.34,z[rr],height=.34,label=rr)
                    ax.set_yticks(y,labs);ax.set_xlim(0,1.05);ax.legend()
                    self.save(fig,sec,f'{ds}_{q}_{lane}_family_best',f'{ds} {nice(q)} {lane}: best regional profile coverage',[ds+'_point_regions.csv.gz'],'Each regional maximum can occur at a different point. This is an upper-bound marginal summary, not proof of a shared operator.',z.reset_index())
                # All points, no importance-weighted averaging across schemes.
                for rr in ['DH','VH']:
                    pp=g.loc[g.r.eq(rr)];fig,ax=self.panel(f'{ds}: {nice(q)}–{rr} observable tradeoff','Peak loading-slope change (mV/sweep)','Predictive 6/6 source fraction')
                    tar=self.t.loc[self.t.feature.eq('peak_depolarization_mV')&self.t.contrast.eq('CONTROL_to_'+q)&self.t.component.eq('delta_'+rr)].iloc[0]
                    ax.axvspan(tar.bootstrap_ci_low,tar.bootstrap_ci_high,alpha=.10,label='Experimental interval')
                    for fam,gg in pp.groupby('family'):ax.scatter(gg.delta_peak_depolarization_mV,gg.predictive_ge6,s=5,alpha=.25,label=fam,rasterized=True)
                    ax.set_ylim(-.03,1.05);ax.legend(fontsize=6.5)
                    self.save(fig,sec,f'{ds}_{q}_{rr}_tradeoff',f'{ds} {nice(q)} {rr}: all-point tradeoff',[ds+'_point_regions.csv.gz','experimental_signature_targets.csv'],'Each dot is one operator point aggregated over a fixed phenotype panel. No new ODE integrations. Experimental band concerns the population mean contrast.',pp[['point','family','n_sources','delta_peak_depolarization_mV','predictive_ge6']])
                # maximum regional peak shifts vs lower acceptance target
                x=reach.loc[reach.dataset.eq(ds)&reach.condition.eq(q)&reach.region.eq('DH')]
                fig,ax=self.panel(f'{ds}: {nice(q)} DH signature reach','Family','Peak loading-slope change (mV/sweep)',size=(9,5.6))
                xx=np.arange(len(x));ax.plot(xx,x.maximum,'o',label='Largest sampled DH shift');ax.axhspan(x.target_low.iloc[0],x.target_high.iloc[0],alpha=.12,label='Experimental DH interval')
                ax.set_xticks(xx,[v.replace('_x_',' × ') for v in x.family],rotation=30,ha='right');ax.legend()
                self.save(fig,sec,f'{ds}_{q}_DH_reach',f'{ds} {nice(q)} DH reachability',[ds+'_point_regions.csv.gz','experimental_signature_targets.csv'],'Largest sampled value is not a mathematical global bound; shows whether the sampled space approached the required effect.',x)
        # Retrospective nested convergence: saved points have explicit scramble/index.
        conv=pts['convergence'].copy();meta=conv.point.astype(str).str.extract(r':scr(\d+):(\d+)$')
        if meta.notna().all().all():
            conv['scramble']=meta[0].astype(int);conv['index']=meta[1].astype(int)
            out=[]
            for (q,fam,sc),g in conv.groupby(['q','family','scramble']):
                piv=g.pivot(index=['point','index'],columns='r',values=['strict_ge6','predictive_ge6','delta_peak_depolarization_mV'])
                for budget in [64,128,256,512,1024]:
                    m=piv.loc[piv.index.get_level_values('index')<budget]
                    for lane in ['strict','predictive']:out.append(dict(condition=q,family=fam,scramble=sc,budget=budget,lane=lane,best_balanced_6of6=float(np.minimum(m[(lane+'_ge6','DH')],m[(lane+'_ge6','VH')]).max())))
            zz=pd.DataFrame(out);self.table('retrospective_sobol_profile_convergence',zz)
            for (q,lane),g in zz.groupby(['condition','lane']):
                fig,ax=self.panel(f'Retrospective profile score: {nice(q)} ({lane})','Nested points per scramble','Best balanced 6/6 fraction')
                for fam,gg in g.groupby('family'):
                    ss=gg.groupby('budget').best_balanced_6of6.agg(['median','min','max']);ax.plot(ss.index,ss['median'],marker='o',label=fam);ax.fill_between(ss.index,ss['min'],ss['max'],alpha=.10)
                ax.set_xscale('log',base=2);ax.set_xticks([64,128,256,512,1024],[64,128,256,512,1024]);ax.set_ylim(-.02,1.02);ax.legend(fontsize=7)
                self.save(fig,sec,'convergence_'+q+'_'+lane,'Nested Sobol retrospective '+nice(q)+' '+lane,['convergence_point_regions.csv.gz'],'Median and range across four saved scrambles. Reconstructed Stage337 6/6 score, not the original Stage335 current-based objective.',g)
        self.points=pts
        self.status('3.3.5 Sobol / 3.3.7 rescoring',True,'48 convergence jobs (2,359,296 rows) plus pilot, old point and exact MFA ray; no raw trajectory replay is performed.')
    def hypotheses(self):
        sec='06_hypothesis_comparison'
        for (ds,q,lane),g in self.h.groupby(['dataset','DH_q','lane']):
            g=g.copy();g['hyp_label']=g.hypothesis.map(nice)
            fig,ax=self.panel(f'{ds}: {nice(q)} hypotheses ({lane})','Balanced source fraction','Mapping hypothesis',size=(9,5.2))
            y=np.arange(len(g))
            for j,n in enumerate([6,5,4]):ax.barh(y+(j-1)*.24,g[f'balanced_ge{n}'],height=.24,label=f'≥{n}/6 currents')
            ax.set_yticks(y,g.hyp_label);ax.set_xlim(0,1.05);ax.legend()
            self.save(fig,sec,f'{ds}_{q}_{lane}_coverage',f'{ds} {nice(q)} {lane}: H0–H3 coverage',['hypothesis_summary.csv'],'Minimum of DH and VH within-panel source fractions. A score of 0.25 does not mean 25% of experimental cells were explained.',g[['candidate_id','hypothesis','balanced_ge6','balanced_ge5','balanced_ge4','peak_compatible']])
            # Each scalar contrast has the same units; direct paired effects prevents cancellation artifacts.
            tar=self.t.loc[self.t.feature.eq('peak_depolarization_mV')&self.t.contrast.eq('CONTROL_to_'+q)].set_index('component')
            fig,ax=self.panel(f'{ds}: {nice(q)} peak-signature test ({lane})','Peak loading-slope change (mV/sweep)','Contrast',size=(9.2,5.5))
            for k,comp in enumerate(COMP):
                tv=tar.loc[comp];ax.errorbar(tv.estimate,k,yerr=None,xerr=[[tv.estimate-tv.bootstrap_ci_low],[tv.bootstrap_ci_high-tv.estimate]],fmt='s',capsize=4,label='Experiment, 95% bootstrap' if k==0 else None)
                col='peak_'+comp
                for j,(_,row) in enumerate(g.iterrows()):ax.plot(row[col],k+(j-(len(g)-1)/2)*.065,'o',label=nice(row.hypothesis) if k==0 else None)
            ax.set_yticks(range(3),['DH shift','VH shift','DH − VH']);ax.axvline(0,linestyle=':',linewidth=.8);ax.legend(fontsize=7)
            self.save(fig,sec,f'{ds}_{q}_{lane}_signature',f'{ds} {nice(q)} {lane}: peak-signature comparison',['hypothesis_summary.csv','experimental_signature_targets.csv'],'All three estimates must be compatible; DD alone can look correct because two incorrect shifts cancel. Endpoints may be accepted even when this contrast fails.',g)
        alt=self.alt.copy();self.table('signature_compatible_alternatives_report',alt)
        fig,ax=self.panel('Peak-compatible alternatives: remaining kinetic coverage','Balanced fraction','Candidate alternative',size=(9.2,6.5))
        for j,n in enumerate([6,5,4]):ax.barh(np.arange(len(alt))+(j-1)*.23,alt['balanced_ge'+str(n)],height=.23,label=f'≥{n}/6')
        ax.set_yticks(range(len(alt)),[f'{d} / {l} / {nice(h)}' for d,l,h in zip(alt.dataset,alt.lane,alt.hypothesis)]);ax.set_xlim(0,1.05);ax.legend()
        self.save(fig,sec,'signature_alternative_coverage','Peak-compatible alternatives and their endpoint coverage',['signature_compatible_alternatives.csv'],'All supplied compatible alternatives are simultaneous MFA+Ba candidates. Zero ≥4/6 coverage prevents interpreting signature agreement as a validated mapping.',alt)
        self.stats['leader_rows']=len(self.h);self.stats['leaders_peak_compatible']=int(boolean(self.h.peak_compatible).sum());self.stats['alternatives']=len(alt)
    def ray_and_robustness(self):
        sec='07_exact_MFA_ray';d=self.points['mfa_ray'];src=['mfa_ray_point_regions.csv.gz']
        for lane in ['strict','predictive']:
            for n in [6,5,4]:
                fig,ax=self.panel(f'Exact old-MFA ray: {lane}, ≥{n}/6 currents','Ray magnitude λ','Source fraction')
                for rr,g in d.groupby('r'):ax.plot(g['lambda'],g[f'{lane}_ge{n}'],marker='o',label=f'{rr} (n={int(g.n_sources.iloc[0])})')
                ax.set_ylim(-.03,1.05);ax.legend();self.save(fig,sec,f'{lane}_ge{n}',f'MFA ray: {lane} ≥{n}/6 coverage',src,'λ=0 is identity; λ=1 is the old Stage3.2 endpoint. Each λ is shared within phenotype and across all six currents.',d[['point','r','lambda',f'{lane}_ge{n}']])
        for rr,g in d.groupby('r'):
            tar=self.t.loc[self.t.feature.eq('peak_depolarization_mV')&self.t.contrast.eq('CONTROL_to_MFA')&self.t.component.eq('delta_'+rr)].iloc[0]
            fig,ax=self.panel(f'Exact old-MFA ray: {rr} peak transformation','Ray magnitude λ','Peak loading-slope change (mV/sweep)')
            ax.axhspan(tar.bootstrap_ci_low,tar.bootstrap_ci_high,alpha=.15,label='Experimental interval');ax.axhline(tar.estimate,linestyle=':',label='Experimental mean contrast');ax.plot(g['lambda'],g.delta_peak_depolarization_mV,marker='o',label='Model cohort');ax.legend()
            self.save(fig,sec,'peak_shift_'+rr,'Exact MFA ray peak shift '+rr,src+['experimental_signature_targets.csv'],'DH target is not reached on the tested ray. VH near-zero shift can be experimentally compatible without proving drug insensitivity.',g)
        sec='08_robustness_classifier'
        d=self.load('ray_source_LOSO_summary.csv')
        for lane,g in d.groupby('lane'):
            labels=sorted(g.hypothesis.unique());fig,ax=self.panel('MFA ray: source-omission robustness ('+lane+')','Held-out source 6/6 fraction','Reselected hypothesis',size=(9.5,5.5))
            for j,rr in enumerate(['DH','VH']):
                z=g.loc[g.phenotype.eq(rr)].set_index('hypothesis').reindex(labels);ax.barh(np.arange(len(labels))+(j-.5)*.32,z.held_6of6_fraction,height=.32,label=rr)
            ax.set_yticks(range(len(labels)),[nice(x) for x in labels]);ax.set_xlim(0,1.05);ax.legend()
            self.save(fig,sec,'source_LOSO_'+lane,'MFA ray source omission '+lane,['ray_source_LOSO_summary.csv'],'Mapping is reselected inside each fold. Fractions describe a procedure across model-source folds, not new animals or a single fixed final operator.',g)
        ev=self.ev.copy();counts=ev.groupby(['LDA_status','QDA_status']).size().reset_index(name='n_rows');fig,ax=self.panel('Classifier evidence availability in the review ledger','Source–candidate records','Classifier status',size=(9,4.8))
        ax.barh([f'LDA {a}\nQDA {b}' for a,b in zip(counts.LDA_status,counts.QDA_status)],counts.n_rows)
        self.save(fig,sec,'classifier_availability','Classifier annotation availability',['finalist_source_evidence.csv'],'Repeated source–candidate records are not independent observations. Missing classifier scores are not classifier failures.',counts)
        probs=ev.dropna(subset=['LDA_probability','QDA_probability']).drop_duplicates(['sid','point','q'])
        if len(probs):
            fig,ax=self.panel('Available classifier probabilities','LDA expected-region support','QDA expected-region support')
            for rr,g in probs.groupby('r'):ax.scatter(g.LDA_probability,g.QDA_probability,label=rr,alpha=.5)
            ax.axvline(.5,linestyle=':');ax.axhline(.5,linestyle=':');ax.set_xlim(0,1);ax.set_ylim(0,1);ax.legend()
            self.save(fig,sec,'classifier_probabilities','Available LDA/QDA regional support',['finalist_source_evidence.csv'],'Secondary descriptive layer only. Expected-region kinetic overlap remains a primary pass regardless of classifier preference.',probs)
        vc=self.load('visual_review_decisions_completed.csv');v=vc.visual_decision.fillna('UNSPECIFIED').value_counts()
        fig,ax=self.panel('Visual-review status in the uploaded snapshot',ylabel='Source–candidate records');ax.bar(v.index,v.values)
        self.save(fig,sec,'visual_review_status','Visual-review ledger status',['visual_review_decisions_completed.csv'],'All PENDING means no signed-off human review was present in this upload; later workstation review is not inferred.',v.rename_axis('decision').reset_index(name='count'))
        self.stats['visual_review']=v.to_dict()
        self.status('3.3.6 / 3.3.7 classifiers and source omission',True,'Recorded annotations and exact-ray source-omission summaries available; classifiers do not rank primary matches.')
    def finalists(self):
        sec='09_finalist_details';ff=self.f.copy();ff['source_alias']=ff.sid.map(self.alias)
        for cid,g in ff.groupby('candidate_id',sort=True):
            v=g.iloc[0];ca=self.cids[cid];panelnote=f'{ca}: {v.dataset}; {nice(v.q)}; {nice(v.hypothesis)}; selected under {v.lane}'
            for lane in ['strict','predictive']:
                mat=g.pivot(index='source_alias',columns='current',values='expected_'+lane).astype(int).sort_index()
                fig=self.heat(mat,panelnote+'\n'+lane+' expected-region acceptance','Accepted (overlap permitted)',0,1,True)
                self.save(fig,sec,f'{ca}_{lane}_acceptance',panelnote+' '+lane,['finalist_current_rows.csv.gz'],'All source/current cells shown; no failed currents are dropped. See candidate_aliases.csv for exact mapping ID.',g[['candidate_id','sid','r','current','q','expected_'+lane,'overlap_'+lane,'wrong_only_'+lane]])
            if self.a.candidate_distance:
                mat=g.pivot(index='source_alias',columns='current',values='expected_predictive_normalized').sort_index()
                fig=self.heat(mat,panelnote+'\nEmpirical normalized Mahalanobis distance','Distance / empirical radius',0,None)
                self.save(fig,sec,f'{ca}_predictive_distance',panelnote+' predictive distance',['finalist_current_rows.csv.gz'],'Unity is the multivariate acceptance boundary. Color scale varies across candidates; compare the numbers, not color alone.',g[['candidate_id','sid','current','expected_predictive_normalized']])
        # Lossless deduplicated outcome summary for exact trajectories across repeated candidate roles.
        key=['dataset','q','point','sid','current'];uniq=ff.drop_duplicates(key).copy()
        self.table('review_trajectory_counts',pd.DataFrame({'metric':['candidate_id_count','source_candidate_records','source_current_records','unique_point_source_current_records'], 'value':[ff.candidate_id.nunique(),len(ff.drop_duplicates(['candidate_id','sid'])),len(ff),len(uniq)]}))
        outcomes=[]
        for lane in ['strict','predictive']:
            u=uniq.copy();u['outcome']=np.select([boolean(u['overlap_'+lane]),boolean(u['expected_'+lane]),boolean(u['wrong_only_'+lane])],['Expected + other','Expected only','Other only'],default='Neither')
            z=u.groupby(['q','r','outcome']).size().reset_index(name='n_rows');z['lane']=lane;outcomes.append(z)
            for q,g in z.groupby('q'):
                tab=g.pivot(index='r',columns='outcome',values='n_rows').fillna(0).reindex(columns=['Expected only','Expected + other','Other only','Neither'],fill_value=0);frac=tab.div(tab.sum(axis=1),axis=0)
                fig,ax=self.panel(f'{nice(q)}: selected unique trajectories ({lane})',ylabel='Fraction of reviewed trajectory rows')
                frac.plot.bar(stacked=True,ax=ax,rot=0);ax.set_title(f'{nice(q)}: selected unique trajectories ({lane})');ax.set_ylim(0,1);ax.legend(fontsize=7)
                self.save(fig,'10_acceptance_overlap',q+'_'+lane,'Selected trajectory outcome classes '+nice(q)+' '+lane,['finalist_current_rows.csv.gz'],'Deduplicated within dataset, point, source, current. Conditional on review shortlist, not a success rate over the global search or experimental cells.',frac.reset_index())
        self.table('review_unique_trajectory_outcomes',pd.concat(outcomes,ignore_index=True))
        # One acceptance-leading H2 mapping for each dataset/condition with full panel only.
        for q in ['MFA','BARIUM']:
            lead=self.h.loc[self.h.dataset.eq('pilot')&self.h.DH_q.eq(q)&self.h.lane.eq('predictive')&self.h.hypothesis.eq('H2')]
            if lead.empty:continue
            cid=lead.candidate_id.iloc[0];g=ff.loc[ff.candidate_id.eq(cid)].copy()
            for feat in FEATURES:
                fig,ax=self.panel(f'Full-panel H2 {nice(q)}: '+LABELS[feat],'Pump current (nA)',LABELS[feat])
                for rr in ['DH','VH']:
                    ee=self.e.loc[self.e.q.eq(q)&self.e.r.eq(rr)].groupby('current')[feat].agg(['mean','std'])
                    ax.errorbar(ee.index,ee['mean'],yerr=ee['std'],linestyle=':',capsize=2,label=rr+' experiment ± SD')
                    m=g.loc[g.r.eq(rr)].groupby('current')[feat].agg(['median','min','max']);line,=ax.plot(m.index,m['median'],marker='o',label=rr+' model median');ax.fill_between(m.index,m['min'],m['max'],alpha=.12,color=line.get_color())
                ax.set_xticks(CURRENTS);ax.legend(ncol=2)
                self.save(fig,'10_acceptance_overlap',q+'_H2_'+feat,'Full-panel H2 '+nice(q)+' '+LABELS[feat],['finalist_current_rows.csv.gz','experimental_cells.csv.gz'],'Current-profile summaries of the supplied H2 winner. Individual-source dispersion and experimental variability are displayed, not replaced by a single target curve.',g[['candidate_id','sid','r','current',feat]])
            merged=g.merge(self.b[['sid','current','peak_depolarization_mV']],on=['sid','current'],suffixes=('','__C'),validate='one_to_one');merged['model_shift']=merged.peak_depolarization_mV-merged.peak_depolarization_mV__C
            fig,ax=self.panel(f'Full-panel H2: CONTROL → {nice(q)} peak change','Pump current (nA)','Peak depolarization change (mV)')
            for rr in ['DH','VH']:
                exp=self.e.loc[self.e.r.eq(rr)&self.e.q.isin(['CONTROL',q])].groupby(['q','current']).peak_depolarization_mV.mean().unstack(0)
                ax.plot(exp.index,exp[q]-exp.CONTROL,linestyle=':',marker='s',label=rr+' experimental group contrast')
                m=merged.loc[merged.r.eq(rr)].groupby('current').model_shift.agg(['mean','min','max']);line,=ax.plot(m.index,m['mean'],marker='o',label=rr+' model paired mean');ax.fill_between(m.index,m['min'],m['max'],alpha=.12,color=line.get_color())
            ax.legend();ax.set_xticks(CURRENTS)
            self.save(fig,'10_acceptance_overlap',q+'_H2_peak_change','Full-panel H2 peak transformation '+nice(q),['finalist_current_rows.csv.gz','baseline_canonical.csv.gz','experimental_cells.csv.gz'],'Experimental contrast uses independent condition populations; model difference uses the same frozen source. Source-specific and population uncertainty are not interchangeable.',merged[['candidate_id','sid','r','current','model_shift']])
    def baseline_details(self):
        if not self.a.source_detail:return
        for sid,g in self.b.groupby('sid'):
            alias=self.alias[sid]
            for feat in FEATURES:
                fig,ax=self.panel(f'{alias}: frozen CONTROL '+LABELS[feat],'Pump current (nA)',LABELS[feat])
                ee=self.e.loc[self.e.q.eq('CONTROL')]
                for cell,h in ee.groupby('cell'):ax.plot(h.current,h[feat],alpha=.2,linewidth=.7)
                ax.plot(g.current,g[feat],marker='o',linewidth=2,label=f'Model {alias}');ax.legend();ax.set_xticks(CURRENTS)
                self.save(fig,'11_source_profiles',alias+'_'+feat,alias+' CONTROL '+LABELS[feat],['baseline_canonical.csv.gz','experimental_cells.csv.gz'],'Thin curves are 11 independent CONTROL cell profiles. Model source is one fixed intrinsic configuration with its frozen source-specific stimulation profile.',g[['sid','r','current',feat]])
    def optional_traces(self):
        # Supplied experimental time series are a 35-cell snapshot; explicitly report incompleteness.
        if self.a.experimental_traces:
            p=Path(self.a.experimental_traces).resolve(strict=True);d=read(p);self.sources['earlier_experimental_traces']=dict(path=str(p),sha256=sha(p),bytes=p.stat().st_size)
            metadata=self.e
            if self.a.trace_metadata:
                mp=Path(self.a.trace_metadata).resolve(strict=True)
                self.sources['earlier_trace_metadata.csv']=dict(path=str(mp),sha256=sha(mp),bytes=mp.stat().st_size)
                metadata=read(mp).rename(columns={'condition':'q','region':'r','cell_id':'cell','current_na':'current'})
            meta=metadata[['q','r','cell','current','baseline_mV','stim_onset_s']].copy()
            d=d.rename(columns={'condition':'q','region':'r','cell_id':'cell','current_na':'current'}).merge(meta,on=['q','r','cell','current'],how='left',validate='many_to_one')
            require(d.baseline_mV.notna().all() and d.stim_onset_s.notna().all(),'Trace alignment metadata absent')
            d['time']=d.t_s-d.stim_onset_s;d['depolarization']=d.Vm_mV-d.baseline_mV
            ledger=d[['q','r','cell']].drop_duplicates();self.table('experimental_trace_subset_ledger',ledger)
            for (q,rr),g in d.groupby(['q','r']):
                fig,ax=self.panel(f'Recorded time series: {nice(q)}–{rr} ({g.cell.nunique()} cells)','Time from stimulation onset (s)','Baseline-relative Vm (mV)')
                # Original downsampled files share aligned sampling for a current; interpolation
                # only for display and never enters statistical calculations.
                for cur,h in g.groupby('current'):
                    lo=max(c.time.min() for _,c in h.groupby('cell'));hi=min(c.time.max() for _,c in h.groupby('cell'));grid=np.linspace(lo,hi,700)
                    curves=np.stack([np.interp(grid,c.time,c.depolarization) for _,c in h.groupby('cell')]);ax.plot(grid,curves.mean(axis=0),label=f'{cur} nA');ax.fill_between(grid,curves.mean(axis=0)-curves.std(axis=0,ddof=1),curves.mean(axis=0)+curves.std(axis=0,ddof=1),alpha=.10)
                ax.legend(ncol=3);ax.axvline(0,linestyle=':',linewidth=.8)
                self.save(fig,'12_time_series','experimental_'+q+'_'+rr,'Experimental traces '+nice(q)+' '+rr,['earlier_experimental_traces','earlier_trace_metadata.csv'],'Display: mean ± SD of supplied recordings, aligned by recorded onset and baseline. Earlier 35-cell trace snapshot: DH CONTROL has 5 cells, not all 7 used in the primary feature analysis.')
            self.status('Experimental membrane time series',True,'35-cell earlier trace snapshot; two additional DH CONTROL time series not supplied.')
        else:self.status('Experimental membrane time series',False,'No time-series file selected.','complete_kpump_downsampled_traces.csv.gz')
        found=[]
        if self.a.trace_root:
            tr=Path(self.a.trace_root).expanduser().resolve(strict=True)
            found=sorted(tr.rglob('model_trajectories.csv.gz'))
            for path in found:
                d=read(path);req={'sid','r','q','current','relative_t_s','depolarization_mV'};require(req.issubset(d),'Unrecognized model trace schema: '+str(path))
                candidate=path.parent.name
                for (sid,q),g in d.groupby(['sid','q']):
                    require(set(g.current)==set(CURRENTS),'Incomplete six-current trajectory set')
                    fig,ax=self.panel(f'{candidate[:8]} / {self.alias.get(sid,sid)} / {nice(q)}','Time from stimulus onset (s)','Baseline-relative Vm (mV)')
                    for cur,h in g.groupby('current'):ax.plot(h.relative_t_s,h.depolarization_mV,label=f'{cur} nA')
                    ax.legend(ncol=3);self.save(fig,'12_time_series',slug(candidate+'_'+sid+'_'+q),'Model six-current traces '+str(sid)+' '+nice(q),[str(path)],'Recorded ODE replay only. No reconstruction from feature vectors; review replay_feature_check.csv before interpreting numerical identity.')
        self.status('Model CONTROL / MFA / MFA+Ba time series',bool(found),f'{len(found)} recorded trajectory bundles found. No ODE calls made.','trace_overlay_v3372/<candidate>/model_trajectories.csv.gz plus replay_feature_check.csv')
    def optional_stages(self):
        # Explicit adapters for upstream artifacts. No guessed numeric plots.
        sr=Path(self.a.stage33_root).expanduser().resolve() if self.a.stage33_root else None
        need={
          'Enrichment attrition':'stage33_DH_enrichment_predictions_full.csv.gz',
          'Multicurrent pre-freeze qualification':'stage33_source_multicurrent_qualification_full.csv',
          'Source-manifold edges':'stage33_source_manifold_edges.csv',
          'Proposal-prior focused bounds':'stage33_operator_focused_bounds.csv'}
        for title,fn in need.items():
            hits=list(sr.rglob(fn)) if sr and sr.exists() else []
            if not hits:self.status(title,False,'Exact upstream result table absent from the provided inputs.',fn);continue
            require(len(hits)==1,'Ambiguous upstream file '+fn);d=read(hits[0]);self.table('upstream_'+slug(title),d)
            self.status(title,True,'Table inventoried; schema recorded, no generic numeric-column plots fabricated.',str(hits[0]))
        hr=Path(self.a.stage338_root).expanduser().resolve() if self.a.stage338_root else None
        # Two named sequential output schemas appeared in delivered implementations;
        # either is accepted explicitly, never treated as a simultaneous score table.
        paths=[]
        if hr and hr.exists():
            for fn in ['sequential_total_CONTROL_to_BARIUM.csv','sequential_scores.csv','sequential_summary.csv']:
                paths+=list(hr.rglob(fn))
        for p in paths:
            d=read(p);x=next((c for c in ['gamma','gki_factor','incremental_gki_factor'] if c in d),None)
            coverage=next((c for c in ['balanced_ge6','balanced_6of6','balanced_expected_pass_fraction'] if c in d),None)
            require(x and coverage,'Sequential table present but schema not supported; do not infer semantics: '+str(p))
            fig,ax=self.panel('Sequential MFA → MFA+Ba: saved coverage','Incremental Kir factor','Balanced coverage')
            for lane,g in d.groupby('lane') if 'lane' in d else [('saved',d)]:ax.plot(g[x],g[coverage],marker='o',label=lane)
            ax.set_xscale('symlog',linthresh=1e-6);ax.legend();self.save(fig,'13_sequential','coverage_'+slug(p.stem),'Sequential combined-perturbation coverage',[str(p)],'Saved sequential calculations only. Interpretation requires a locked MFA mapping and linked source IDs; gamma=0 is displayed explicitly.',d)
            for comp in ['peak_delta_DH','peak_delta_VH','peak_delta_DD','peak_delta_DH_minus_VH']:
                if comp not in d:continue
                fig,ax=self.panel('Sequential total contrast: '+comp,'Incremental Kir factor','Peak loading-slope contrast (mV/sweep)')
                for lane,g in d.groupby('lane') if 'lane' in d else [('saved',d)]:ax.plot(g[x],g[comp],marker='o',label=lane)
                ax.set_xscale('symlog',linthresh=1e-6);ax.legend();self.save(fig,'13_sequential',slug(comp+'_'+p.stem),comp+' under sequential Ba',[str(p)],'Total CONTROL→MFA+Ba contrast. The incremental MFA→MFA+Ba difference is a distinct secondary contrast.',d)
        self.status('Locked sequential MFA → MFA+Ba calculation',bool(paths),'Sequential results generated only when the actual saved table is supplied. Simultaneous BARIUM rows are not substituted.','locked_MFA.json; sequential score tables; source-current results; replay receipts')
        self.status('Stage3.3.8 reachability / heavy screen / basin results',bool(hr and hr.exists()),'No final-search numerical result is inferred from implementation instructions. See supplied file inventory.','Complete Stage338 result tree, including reachability gate, screen leaders, basin and sequential outputs')
    def finish(self):
        fm=pd.DataFrame(self.figures);fm.to_csv(self.out/'figure_manifest.csv',index=False)
        pd.DataFrame(self.availability).to_csv(self.out/'analysis_availability.csv',index=False)
        (self.out/'input_provenance.json').write_text(json.dumps(self.sources,indent=2))
        self.stats.update(version=VERSION,n_figures=len(fm),figure_sections=fm.groupby('section').size().to_dict(),results_scope='Supplied completed tables; absent sequential/Stage338 outputs are not results.')
        (self.out/'numerical_summary.json').write_text(json.dumps(self.stats,indent=2,default=str))
        cards=[]
        for sec,g in fm.groupby('section',sort=True):
            cards.append(f'<h2 id="{html.escape(sec)}">{html.escape(sec)}</h2>')
            for row in g.to_dict('records'):
                cards.append(f'<article><h3>{html.escape(row["title"])}</h3><a href="{row["pdf"] or row["png"]}"><img loading="lazy" src="{row["png"]}"/></a><p>{html.escape(row["interpretation"])}</p><small>Sources: {html.escape(row["source_tables"])}</small></article>')
        (self.out/'gallery.html').write_text('<!doctype html><meta charset="utf-8"><title>Stage 3.3 figure atlas</title><style>body{max-width:1150px;margin:auto;padding:2em;font:16px system-ui;line-height:1.5}article{border-top:1px solid #ccc;padding:1em 0}img{max-width:100%;max-height:700px}small{overflow-wrap:anywhere}</style><h1>Stage 3.3 — table-derived figure atlas</h1><p>Each panel links to a vector PDF. Missing-data analyses are listed in analysis_availability.csv. No ODE simulations are performed.</p>'+''.join(cards))
        print(json.dumps(self.stats,indent=2,default=str))

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--stage337',required=True);ap.add_argument('--output',required=True)
    ap.add_argument('--stage33-root');ap.add_argument('--stage338-root');ap.add_argument('--trace-root');ap.add_argument('--experimental-traces')
    ap.add_argument('--trace-metadata',help='Optional feature metadata matching an earlier trace snapshot exactly; never used in primary statistics')
    ap.add_argument('--source-detail',action='store_true');ap.add_argument('--candidate-distance',action='store_true')
    ap.add_argument('--formats',nargs='+',choices=['png','pdf','svg'],default=['png','pdf','svg'])
    a=ap.parse_args();require('png' in a.formats,'PNG is required for the HTML gallery and review atlas')
    ss=Suite(a)
    for method in ['observations','sources_and_stimulation','profile_targets','sampling_and_operators','hypotheses','ray_and_robustness','finalists','baseline_details','optional_traces','optional_stages']:
        print(method,flush=True);getattr(ss,method)()
    ss.finish()
if __name__=='__main__':main()
