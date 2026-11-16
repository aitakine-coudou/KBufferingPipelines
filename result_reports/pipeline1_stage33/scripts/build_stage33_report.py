#!/usr/bin/env python3
"""Build the report, a complete numbered figure atlas, and HTML index.
No scientific results are recomputed. LaTeX source is retained; XeLaTeX is optional
with --no-latex (the report source and the ReportLab atlas are still written).
"""
from pathlib import Path
import argparse,datetime,hashlib,html,json,subprocess,shutil,re
import numpy as np
import pandas as pd
from reportlab.pdfgen import canvas
from reportlab.lib.pagesizes import A4
from reportlab.lib.utils import ImageReader
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import Paragraph
from reportlab.lib.styles import ParagraphStyle
from plot_stage33_complete import read,sha,require,nice

def esc(x):
    replacements = {'\\':r'\textbackslash{}','&':r'\&','%':r'\%','$':r'\$','#':r'\#','_':r'\_','{':r'\{','}':r'\}'}
    s=''.join(replacements.get(ch,ch) for ch in str(x))
    return s.replace('→',r'$\rightarrow$').replace('≥',r'$\geq$').replace('≤',r'$\leq$')

def filetext(text):
    # Let xurl break literal filenames instead of making an unbreakable text word.
    return ' '.join(r'\path{'+word+'}' if '_' in word and '{' not in word else esc(word) for word in str(text).split())

def tabular(headers,rows,caption,fmt=None):
    n=len(headers);fmt=fmt or ('X'+'r'*(n-1))
    lines=[r'\begin{table}[H]\centering\small',r'\caption{'+caption+'}',r'\begin{tabularx}{\textwidth}{'+fmt+'}',r'\toprule',' & '.join(headers)+r'\\\midrule']
    lines+=[' & '.join(row)+r'\\' for row in rows]
    lines += [r'\bottomrule\end{tabularx}',r'\end{table}']
    return '\n'.join(lines)+'\n'

def make_tables(root):
    target=root/'report/tables';target.mkdir(parents=True,exist_ok=True)
    inp=root/'inputs/stage337'
    calc=read(root/'tables/saved_simulation_inventory.csv')
    sourcecounts={'convergence':8,'pilot':20,'mfa_ray':20,'old_mfa':20}
    rows=[]
    for _,v in calc.iterrows():rows.append([esc(v.dataset),str(sourcecounts[v.dataset]),f'{int(v.n_points):,}',f'{int(v.input_rows):,}',str(int(v.n_failed_simulations)),str(int(v.strict_distance_discrepancies))])
    (target/'compute_scope.tex').write_text(tabular(['Dataset','Sources','Points','Rows','Errors','Distance mismatches'],rows,'Saved retrospective computational scope. Points count family-specific numerical evaluations; datasets are not independent biological cohorts.','Xrrrrr'))
    tar=read(inp/'experimental_signature_targets.csv');tar=tar[tar.feature.eq('peak_depolarization_mV')]
    rows=[]
    for _,v in tar.iterrows():rows.append([esc(nice(v.contrast)),esc(v.component.replace('delta_DH_minus_VH','DH minus VH').replace('delta_','')),f'{v.estimate:.4f}',f'[{v.bootstrap_ci_low:.4f}, {v.bootstrap_ci_high:.4f}]'])
    (target/'peak_targets.tex').write_text(tabular(['Contrast','Component','Estimate',r'95\% bootstrap interval'],rows,'Frozen experimental peak-loading-slope targets (mV per sweep). Intervals concern population contrasts, not individual-cell prediction.','Xlrr'))
    h=read(inp/'hypothesis_summary.csv')
    chosen=[('pilot','H2'),('pilot','H0'),('convergence','H2'),('mfa_ray','H0'),('old_mfa','H0')]
    rows=[]
    for ds,hyp in chosen:
        v=h[(h.dataset==ds)&(h.DH_q=='MFA')&(h.lane=='predictive')&(h.hypothesis==hyp)].iloc[0]
        rows.append([esc(ds)+' / '+hyp,f'{v.balanced_ge6:.3f}',f'{v.balanced_ge5:.3f}',f'{v.peak_delta_DH:.4f}',f'{v.peak_delta_VH:.4f}',f'{v.peak_delta_DH_minus_VH:.4f}'])
    (target/'mfa_key_candidates.tex').write_text(tabular(['Dataset / hypothesis',r'$b_{\geq6}$',r'$b_{\geq5}$',r'$\delta_{DH}$',r'$\delta_{VH}$',r'$\Delta\Delta$'],rows,'Selected MFA predictive leaders: endpoint coverage and model peak contrasts. Source panel sizes differ between datasets.','Xrrrrr'))
    a=read(root/'tables/all_point_reachability.csv');a=a[(a.condition=='MFA')&(a.region=='DH')]
    rr=a.groupby('dataset').agg(points=('n_points','sum'),maximum=('maximum','max'),target_lower=('target_low','first'),n_inside=('n_within_target','sum'))
    rows=[[esc(k),f'{int(v.points):,}',f'{v.maximum:.5f}',f'{v.target_lower:.5f}',str(int(v.n_inside))] for k,v in rr.iterrows()]
    (target/'reachability.tex').write_text(tabular(['Dataset','MFA points','Largest DH shift','Experimental lower bound','Inside interval'],rows,'DH peak-signature reach in the saved MFA point clouds. A finite sampled maximum is not a continuous-space bound.','Xrrrr'))
    register=[('D01','sources_frozen.csv','Retained intrinsic sources; origins; profile gates; structural and sustained-state summaries.'),('D02','baseline_canonical.csv.gz','Frozen six-current CONTROL features and external inputs.'),('D03','experimental_cells.csv.gz','37-cell canonical feature table and repeated-measure IDs.'),('D04','acceptance_radii.csv','54 saved fixed and empirical-CV radii.'),('D05','experimental_signature_targets.csv','Experimental primary peak and retired sensitivity targets.'),('D06','experimental_GEE_contrasts.csv','Saved group contrasts and model-fit metadata.'),('D07','candidate_registry.csv.gz','Retained candidate mapping registry; not all tested cross-region pairs.'),('D08','hypothesis_summary.csv','56 acceptance-leading mapping records.'),('D09','signature_compatible_alternatives.csv','Ten peak-compatible combined-operator alternatives.'),('D10','finalist_current_rows.csv.gz','6,480 selected source/current rows; seven-feature acceptance decisions.'),('D11','finalist_source_evidence.csv','1,080 source/candidate review and classifier records.'),('D12','ray_source_LOSO_summary.csv','Exact-ray fold-reselected source-omission procedure.'),('D13','convergence_point_regions.csv.gz','All convergence point/region aggregates.'),('D14','pilot_point_regions.csv.gz','Full-panel pilot point/region aggregates.'),('D15','mfa_ray_point_regions.csv.gz','21 exact-MFA-ray magnitudes and two regions.'),('D16','old_mfa_point_regions.csv.gz','One historical MFA point on the whole-cell panel.'),('D17','scan_audit.json','Prediction counts, simulated source sets, failures and distance checks.'),('D18','visual_review_decisions_completed.csv','Uploaded PENDING review decisions; filename is not completion evidence.'),('D19','experimental_bootstrap.npz','2,000 saved whole-cell bootstrap draws.'),('D20','search_pool_audit.csv','Restricted cross-region pool sizes and tested-pair summaries.')]
    lines=[r'\small\begin{longtable}{>{\RaggedRight\arraybackslash}p{.07\textwidth}>{\RaggedRight\arraybackslash}p{.42\textwidth}>{\RaggedRight\arraybackslash}p{.42\textwidth}}',r'\toprule ID & Saved product & Role\\\midrule\endhead']
    erows=[]
    for sid,name,note in register:
        lines.append(sid+' & '+r'\path{'+name+'} & '+esc(note)+r'\\[4pt]');p=inp/name;erows.append({'source_id':sid,'path':'inputs/stage337/'+name,'sha256':sha(p),'role':note})
    lines.append(r'\bottomrule\end{longtable}\normalsize');(target/'evidence_register.tex').write_text('\n'.join(lines))
    pd.DataFrame(erows).to_csv(root/'tables/evidence_register.csv',index=False)
    missing=read(root/'analysis_availability.csv');missing=missing[~missing.available]
    lines=[r'\small\begin{longtable}{>{\RaggedRight\arraybackslash}p{.29\textwidth}>{\RaggedRight\arraybackslash}p{.63\textwidth}}',r'\toprule Analysis & Required input\\\midrule\endhead']
    for _,v in missing.iterrows():lines.append(esc(v.stage)+' & '+filetext(v.required_to_complete)+r'\\[6pt]')
    lines.append(r'\bottomrule\end{longtable}\normalsize');(target/'missing_outputs.tex').write_text('\n'.join(lines))

def make_main(root):
    ref=(root/'reference/integrated_pipeline_report.tex').read_text()
    pre=ref.split(r'\title{',1)[0]
    pre=pre.replace('Integrated Results and Methods','Stage 3.3 Results and Methods')
    pre=pre.replace('enhanced,breakable,','enhanced,')
    for titlecolor in ['navy','resultgreen','caution','deepred']:
        pre=pre.replace('coltitle='+titlecolor,'coltitle=white')
    pre=pre.replace('pdftitle={Experimentally Constrained Degeneracy and Regional Phenotype Mapping in a Minimal Astrocytic Potassium-Buffering Model}', 'pdftitle={Whole-Cell Source Qualification and Regional Perturbation Validation: Stage 3.3}')
    # Same typefaces, headings, callout palette and chapter structure as supplied prior report.
    pre=pre.replace(r'\graphicspath{{main_figures/}{figures_atlas_stage2/}{figures_atlas_stage3/}}',r'\graphicspath{{../figures/}}')
    pre+=r'''
\emergencystretch=3em
\newcommand{\reportpair}[4]{%
\begin{figure}[H]\centering
\includegraphics[width=0.94\textwidth,height=0.285\textheight,keepaspectratio]{../figures/#1.pdf}\\[3mm]
\includegraphics[width=0.94\textwidth,height=0.285\textheight,keepaspectratio]{../figures/#2.pdf}
\caption[#3]{\textbf{#3.} #4}\end{figure}}
\newcommand{\reportsingle}[3]{%
\begin{figure}[H]\centering
\includegraphics[width=0.96\textwidth,height=0.58\textheight,keepaspectratio]{../figures/#1.pdf}
\caption[#2]{\textbf{#2.} #3}\end{figure}}
\title{\sffamily\bfseries Whole-Cell Source Qualification and Regional Perturbation Validation\\[4mm]
\Large Stage 3.3 Results and Methods\\[3mm]\large From gate-aware sources to the MFA-plus-barium implementation boundary}
\author{\normalsize A source-grounded scientific drafting report\\\normalsize Following the supplied Stage-2 and integrated Stage-3.2 report format}
\date{Evidence snapshot compiled September 16, 2026}
\begin{document}\maketitle
'''
    body=(root/'report/report_body.tex').read_text()
    # The tall pairs are vertically stacked for legible labels, not tiny multi-panel mosaics.
    body=body.replace('Left:', 'Upper panel:').replace('Right:', 'Lower panel:').replace('Left: ', 'Upper panel: ').replace('Right: ', 'Lower panel: ')
    (root/'report/main.tex').write_text(pre+body+'\n\\end{document}\n')

def build_atlas(root):
    m=read(root/'figure_manifest.csv');dest=root/'Stage33_Figure_Atlas.pdf'
    # Fonts are installed locally; never copied into the deliverable.
    font='/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf'
    if Path(font).exists():pdfmetrics.registerFont(TTFont('Atlas',font));fname='Atlas'
    else:fname='Helvetica'
    ps=ParagraphStyle('caption',fontName=fname,fontSize=8.1,leading=10.4,spaceAfter=5)
    pagew,pageh=A4;c=canvas.Canvas(str(dest),pagesize=A4);c.setTitle('Stage 3.3 — complete table-derived figure atlas')
    def para(text,x,y,width,size=8.1):
        sty=ParagraphStyle('x',parent=ps,fontSize=size,leading=size*1.25);p=Paragraph(text,sty);_,h=p.wrap(width,pageh);p.drawOn(c,x,y-h);return y-h
    c.setFont(fname,22);c.drawString(42,pageh-76,'Stage 3.3 figure atlas')
    para(f'{len(m)} newly generated panels · numerical tables, source/candidate profiles, and explicit experimental sensitivities',42,pageh-110,pagew-84,12)
    para('This atlas contains no invented model trajectories and no inferred sequential result. The package includes vector PDF/SVG and PNG originals, plotting scripts, a provenance manifest, and an explicit missing-data registry. The 420 supplied historical QC images are retained separately as original snapshots.',42,pageh-170,pagew-84,10)
    y=pageh-270
    for section,g in m.groupby('section',sort=True):y=para(html.escape(section.replace('_',' '))+f' — {len(g)} panels',42,y,pagew-84,10)-5
    c.showPage();page=2
    # Two panels/page, with large plots and compact captions. Portrait heatmaps get their own page.
    buffer=[]
    def page_slots(rows):
        nonlocal page
        c.setFont(fname,8);c.drawString(35,pageh-24,'Stage 3.3 — table-derived figure atlas');c.drawRightString(pagew-35,pageh-24,str(page))
        tall=len(rows)==1;slots=[(40,80,pagew-80,pageh-132)] if tall else [(40,pageh/2+12,pagew-80,pageh/2-58),(40,42,pagew-80,pageh/2-58)]
        for row,(x,y,ww,hh) in zip(rows,slots):
            title=f'{row["section"]} | {row["title"]}'
            top=y+hh;top=para(html.escape(title),x,top,ww,10)-5
            footer=f'<b>Source:</b> {html.escape(row["source_tables"])}<br/>{html.escape(row["interpretation"])}'
            p=Paragraph(footer,ps);_,ph=p.wrap(ww,hh)
            path=root/row['png'];im=ImageReader(str(path));iw,ih=im.getSize();maxh=top-y-ph-8;scale=min(ww/iw,maxh/ih)
            c.drawImage(im,x+(ww-iw*scale)/2,y+ph+8+(maxh-ih*scale)/2,iw*scale,ih*scale,mask='auto')
            p.drawOn(c,x,y)
            c.bookmarkPage(row['figure_id']);c.addOutlineEntry(row['title'][:110],row['figure_id'],level=0,closed=False)
        c.showPage();page+=1
    for row in m.to_dict('records'):
        from PIL import Image
        with Image.open(root/row['png']) as im:iw,ih=im.size
        tall=ih/iw>1.0
        if tall:
            if buffer:page_slots(buffer);buffer=[]
            page_slots([row])
        else:
            buffer.append(row)
            if len(buffer)==2:page_slots(buffer);buffer=[]
    if buffer:page_slots(buffer)
    c.save();return dest,page-1

def gallery(root):
    fm=read(root/'figure_manifest.csv');cards=[]
    for sec,g in fm.groupby('section',sort=True):
        cards.append('<h2>'+html.escape(sec.replace('_',' '))+'</h2>')
        for row in g.to_dict('records'):
            cards.append('<article><h3>'+html.escape(row['title'])+'</h3><a href="'+row['pdf']+'"><img loading="lazy" src="'+row['png']+'"/></a><p>'+html.escape(row['interpretation'])+'</p><small>Sources: '+html.escape(row['source_tables'])+'</small></article>')
    (root/'gallery.html').write_text('<!doctype html><meta charset="utf-8"><title>Stage 3.3 complete atlas</title><style>body{font:16px system-ui;line-height:1.5;max-width:1150px;margin:auto;padding:2em}article{border-top:1px solid #ccc;padding:1em 0}img{max-width:100%;max-height:750px}small{overflow-wrap:anywhere}</style><h1>Stage 3.3 figure atlas</h1><p>'+str(len(fm))+' generated panels. Click each image for its vector PDF. Missing sequential/replay outputs are not fabricated.</p>'+''.join(cards))

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--bundle-root',type=Path,default=Path(__file__).resolve().parents[1]);p.add_argument('--no-latex',action='store_true');a=p.parse_args();root=a.bundle_root.resolve(strict=True)
    make_tables(root);make_main(root);atlas,pages=build_atlas(root);gallery(root)
    npth=root/'numerical_summary.json'
    data=json.loads(npth.read_text()); fm=read(root/'figure_manifest.csv')
    data['n_figures']=len(fm);data['figure_sections']=fm.groupby('section').size().to_dict()
    npth.write_text(json.dumps(data,indent=2)+'\n')
    if not a.no_latex:
        require(shutil.which('xelatex') is not None,'XeLaTeX required for the report PDF; use --no-latex to generate source/atlas only.')
        for i in range(3):
            result=subprocess.run(['xelatex','-interaction=nonstopmode','-halt-on-error','main.tex'],cwd=root/'report',stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
            (root/'report'/f'build_pass_{i+1}.txt').write_text(result.stdout)
            require(result.returncode==0,'XeLaTeX failed; inspect report/build_pass_'+str(i+1)+'.txt')
        shutil.copy2(root/'report/main.pdf',root/'Stage33_Results_Methods.pdf')
    print(json.dumps({'atlas':str(atlas),'atlas_pages':pages,'figures':len(read(root/'figure_manifest.csv')),'report':str(root/'Stage33_Results_Methods.pdf')},indent=2))
if __name__=='__main__':main()
