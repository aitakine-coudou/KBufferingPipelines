#!/usr/bin/env python3
"""Optional upstream Stage33 figure adapters. No ODE calls and no reclassification.
Writes only a separate figure/output directory. Unknown schemas produce an
explicit error rather than a generic plot or a fabricated zero result.
"""
from pathlib import Path
import argparse,json,textwrap
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from plot_stage33_complete import sha,read,require,boolean,nice,slug

def run(a):
    root=Path(a.stage33).expanduser().resolve(strict=True);out=Path(a.output).resolve()
    require(out!=root and root not in out.parents,'Output must be outside input results')
    out.mkdir(parents=True,exist_ok=True)
    figs=[];coverage=[]
    def find(name):
        hits=list(root.rglob(name));require(len(hits)<=1,'Ambiguous file '+name)
        if not hits:coverage.append({'file':name,'status':'NOT_SUPPLIED'});return None
        coverage.append({'file':name,'status':'FOUND','sha256':sha(hits[0])});return hits[0]
    def save(fig,name,title,p,note):
        dest=out/'figures/15_upstream';dest.mkdir(parents=True,exist_ok=True);fig.tight_layout()
        for ext in ['png','pdf','svg']:fig.savefig(dest/(name+'.'+ext),dpi=180,bbox_inches='tight')
        plt.close(fig);figs.append(dict(figure_id='15_upstream/'+name,section='15_upstream',title=title,source_tables=str(p),interpretation=note,status='GENERATED_FROM_TABLES',png='figures/15_upstream/'+name+'.png',pdf='figures/15_upstream/'+name+'.pdf',svg='figures/15_upstream/'+name+'.svg',sha256=sha(dest/(name+'.png'))))
    p=find('stage33_source_multicurrent_structural_qualification_full.csv')
    if p:
        d=read(p);req=['expected_phenotype','regularized_path_n_currents_accepted','physical_pass_all_currents','profile_gate_policy_pass','profile_mechanism_consistent','profile_structural_all_six'];require(set(req)<=set(d),'Unrecognized qualification schema')
        rows=[]
        for region,g in d.groupby('expected_phenotype'):
            mask=pd.Series(True,index=g.index);rows.append([region,'Entered',len(g)])
            for label,test in [('6/6 CONTROL',g.regularized_path_n_currents_accepted.eq(6)),('Physical',boolean(g.physical_pass_all_currents)),('Gate policy',boolean(g.profile_gate_policy_pass)),('Mechanism consistent',boolean(g.profile_mechanism_consistent)),('6/6 structural',boolean(g.profile_structural_all_six))]:mask &= test;rows.append([region,label,int(mask.sum())])
        z=pd.DataFrame(rows,columns=['region','step','n']);fig,ax=plt.subplots(figsize=(9,5));labels=z.step.drop_duplicates().tolist()
        for region,g in z.groupby('region'):ax.plot(range(len(g)),g.n,marker='o',label=region)
        ax.set_xticks(range(len(labels)),labels,rotation=25,ha='right');ax.set_ylabel('Unique candidate sources');ax.set_title('All-source qualification attrition');ax.legend();save(fig,'source_attrition','CONTROL-to-Core source attrition',p,'Counts reconstructed from candidate-level records, retaining failed candidates in upstream denominators.')
    p=find('stage33_VH_low_current_gate_audit_by_source.csv')
    if p:
        d=read(p);key=next((c for c in ['strict_low_current_pass','low_current_gate_pass','low_current_qualified','strict_low_current_recruitment_pass'] if c in d),None)
        if key:
            z=boolean(d[key]).value_counts();fig,ax=plt.subplots();ax.bar(z.index.astype(str),z.values);ax.set(title='VH low-current recruitment audit',ylabel='Sources',xlabel=key);save(fig,'VH_low_current','VH low-current recruitment audit',p,'Exact saved audit flag; no new numerical gate.')
        else:coverage.append({'file':str(p),'status':'SCHEMA_REVIEW_REQUIRED','columns':','.join(d.columns)})
    p=find('stage33_source_manifold_edge_summary.csv')
    if p:
        d=read(p);require('CONTROL_accept_fraction' in d,'Missing manifold acceptance column');fig,ax=plt.subplots();ax.hist(d.CONTROL_accept_fraction,bins=np.linspace(0,1,12));ax.set(title='Source-manifold interpolation audit',xlabel='CONTROL-accepted interpolation fraction',ylabel='Audited edges');save(fig,'manifold_acceptance','Manifold edge acceptance',p,'Connectivity under sampled interpolation. Without structural columns, do not claim structural corridors.')
        s=next((c for c in ['structural_robust_fraction','structural_pass_fraction'] if c in d),None)
        if s:
            fig,ax=plt.subplots();ax.scatter(d.CONTROL_accept_fraction,d[s]);ax.set(title='Manifold edge: observable and structural audit',xlabel='CONTROL accepted fraction',ylabel=s);save(fig,'manifold_structure','Manifold structural audit',p,'Structural claims are tied to explicit saved structural results, not inferred from CONTROL fit.')
    p=find('stage33_operator_focused_bounds.csv')
    if p:
        d=read(p);req=['operator_family','coordinate','focused_lower','focused_upper','full_lower','full_upper'];require(set(req)<=set(d),'Unrecognized focused-bound schema')
        for coord,g in d.groupby('coordinate'):
            fig,ax=plt.subplots(figsize=(9,5));g=g.reset_index(drop=True)
            for i,v in g.iterrows():ax.plot([v.full_lower,v.full_upper],[i,i],linewidth=5,alpha=.18);ax.plot([v.focused_lower,v.focused_upper],[i,i],linewidth=2)
            ax.set_yticks(range(len(g)),g.operator_family);ax.set(title='Global / focused proposal bounds: '+coord,xlabel=coord)
            if (g.full_lower>0).all():ax.set_xscale('log')
            save(fig,'prior_'+slug(coord),'Proposal bounds '+coord,p,'Faint lines are full ranges, dark lines focused proposals; these are search design, not posterior confidence intervals.')
    p=find('stage33_experimental_classifier_LOO.csv')
    if p:
        d=read(p);require({'condition','current_na','classifier','correct'}<=set(d),'Unrecognized classifier LOO schema')
        z=d.groupby(['condition','current_na','classifier']).correct.mean().reset_index()
        for q,g in z.groupby('condition'):
            fig,ax=plt.subplots()
            for cl,h in g.groupby('classifier'):ax.plot(h.current_na,h.correct,marker='o',label=cl)
            ax.set(title='Experimental leave-one-cell-out: '+nice(q),xlabel='Pump current (nA)',ylabel='Accuracy',ylim=(0,1));ax.legend();save(fig,'classifier_'+slug(q),'Experimental classifier '+q,p,'Leave-one-cell-out accuracy on experimental data, not a count of independent model validations.')
    for filename,columns,title in [
        ('stage33_locked_confirmation_scores.csv',['balanced_expected_pass_fraction','balanced_ge6'],'Locked confirmation'),
        ('stage33_FIM_null_robustness_scores.csv',['balanced_expected_pass_fraction','accepted_fraction'],'Weak/null source perturbations'),
        ('stage33_operator_basin_summary.csv',['basin_accepted_fraction','robust_fraction','balanced_expected_pass_fraction'],'Operator-basin robustness')]:
        p=find(filename)
        if p:
            d=read(p);c=next((x for x in columns if x in d),None)
            if c:
                fig,ax=plt.subplots();ax.hist(pd.to_numeric(d[c],errors='coerce').dropna(),bins=12);ax.set(title=title,xlabel=c,ylabel='Saved records');save(fig,slug(filename),title,p,'Summary of exactly the saved analysis; no missing negative-control or structural result is assumed to have passed.')
            else:coverage.append({'file':str(p),'status':'SCHEMA_REVIEW_REQUIRED','columns':','.join(d.columns)})
    mf=out/'figure_manifest.csv';old=read(mf) if mf.exists() else pd.DataFrame()
    if len(old):old=old.loc[old.section.ne('15_upstream')]
    pd.concat([old,pd.DataFrame(figs)],ignore_index=True).to_csv(mf,index=False);pd.DataFrame(coverage).to_csv(out/'upstream_optional_coverage.csv',index=False)
    print(json.dumps({'generated':len(figs),'coverage':coverage},indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--stage33',required=True);p.add_argument('--output',required=True);run(p.parse_args())
