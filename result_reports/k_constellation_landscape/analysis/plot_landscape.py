"""Reporting-only plots of fixed model constellations and their load responses.
Every chart uses its own Matplotlib figure. PDF assembly combines saved figures,
not subplot axes. Colours were explicitly requested by the user.
"""
from __future__ import annotations
from pathlib import Path
import json,hashlib,math
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize,LogNorm,to_hex
from matplotlib.patches import Rectangle,ConnectionPatch
from matplotlib.lines import Line2D
from mpl_toolkits.mplot3d import proj3d
from scipy.cluster.hierarchy import dendrogram
import fitz
R=Path(__file__).resolve().parents[1];O=R/'outputs';F=R/'figures';F.mkdir(parents=True,exist_ok=True)
C=pd.read_csv(O/'parameter_coordinates.csv');D=pd.read_csv(O/'landscape_features.csv')
PRIMARY=D[D.kind.eq('pulse')&D.eps_per_s.eq(.1)&D.formulation.eq('cumulative')].copy()
ORDER=C.sort_values('parameter_row_order').display_id.tolist()
palette=list(plt.get_cmap('tab20').colors)
ix={'D1':0,'D2':2,'D3':4,'V1':8};remaining=[i for i in range(20) if i not in ix.values()]
for mid,j in zip([m for m in C.display_id if m not in ix],remaining):ix[mid]=j
COL={m:to_hex(palette[ix[m]]) for m in C.display_id}
CMAP=plt.get_cmap('viridis').copy();CMAP.set_bad('#dedede')
FEATURES={'Ko_peak_mM':('Peak extracellular potassium','mM','peak'),
 'Ko_end_mM':('Potassium at 180 s','mM','endpoint'),
 'Tau_decay_s':('Post-stimulus decay: log-fit tau','s','tau'),
 't1e_s':('Direct time to 1/e recovery','s','t1e'),
 'evoked_amplitude_mM':('Evoked potassium amplitude','mM','amplitude'),
 'tau_fit_R2':('Decay-fit goodness of fit','log-domain R²','fit_R2'),
 'gate_max0_30':('Maximum recruitment during the 30-s input','fraction','gate'),
 'sham_subtracted_end_mM':('Endpoint minus matched no-load endpoint','mM','sham_endpoint')}
manifest=[]
plt.rcParams.update({'font.size':10,'axes.titlesize':12,'axes.labelsize':10,'xtick.labelsize':9,'ytick.labelsize':9,
                     'pdf.fonttype':42,'svg.fonttype':'none','legend.fontsize':8.5})


def chosen(kind='pulse',eps=.1,form='cumulative'):
 return D[D.kind.eq(kind)&D.eps_per_s.eq(eps)&D.formulation.eq(form)].copy()


def norm_for(feature,kind='pulse',eps=.1):
 # Common scale across four/twenty sources and both model versions for this input family.
 x=D[D.kind.eq(kind)&D.eps_per_s.eq(eps)][feature].to_numpy();x=x[np.isfinite(x)]
 if not len(x):return Normalize(0,1)
 lo,hi=float(x.min()),float(x.max())
 if feature=='gate_max0_30':return Normalize(0,1)
 if abs(hi-lo)<1e-12:hi=lo+1e-3
 return LogNorm(lo,hi) if feature in ['Tau_decay_s','t1e_s'] and lo>0 else Normalize(lo,hi)


def set_cb_ticks(cb,norm):
 if isinstance(norm,LogNorm):
  ticks=[x for x in [.01,.03,.1,.3,.5,1,2,3,5,10,15,20,30,50,100,200,300] if norm.vmin<=x<=norm.vmax]
  if len(ticks)>7:ticks=ticks[::2]
  cb.set_ticks(ticks);cb.set_ticklabels([f'{x:g}' for x in ticks])

def save(fig,name,kind,features,scope):
 pdf=F/(name+'.pdf');png=F/(name+'.png')
 fig.savefig(pdf);fig.savefig(png,dpi=160);plt.close(fig)
 manifest.append({'figure_id':name,'pdf':str(pdf.relative_to(R)),'png':str(png.relative_to(R)),
   'source_table':'outputs/landscape_features.csv; outputs/parameter_coordinates.csv',
   'features':features,'kind':kind,'scope':scope,'sha256':hashlib.sha256(pdf.read_bytes()).hexdigest()})
 return pdf


def style3d(ax):
 ax.set_xlabel('Gate midpoint T50 (mM)',labelpad=10)
 ax.set_ylabel('gKir (native coefficient; log)',labelpad=12)
 ax.set_zlabel('α1/α2 = gt/gs (log scale)',labelpad=12)
 ax.set_xlim(-52,146);ax.set_ylim(np.log10(15),np.log10(1000));ax.set_zlim(np.log10(.006),np.log10(20))
 yt=[20,50,100,300,1000];zt=[.01,.03,.1,.3,1,3,10]
 ax.set_yticks(np.log10(yt),[str(x) for x in yt]);ax.set_zticks(np.log10(zt),[f'{x:g}' for x in zt])
 ax.view_init(elev=23,azim=-62);ax.set_box_aspect((1.2,1,1))
 for a in [ax.xaxis,ax.yaxis,ax.zaxis]:a.pane.set_facecolor((.98,.98,.98,1));a._axinfo['grid']['color']=(.84,.86,.88,.6)


def glyphs(feature,subset='four'):
 g=PRIMARY.copy();cs=C[C.selected_four].copy() if subset=='four' else C.copy()
 fig=plt.figure(figsize=(12,8));ax=fig.add_axes([.20,.19,.60,.67],projection='3d');style3d(ax)
 for _,r in cs.iterrows():
  ax.scatter([r.gate_midpoint_mM],[r.log10_gKir],[r.log10_alpha1_over_alpha2],s=85 if r.selected_four else 48,
      c=[COL[r.display_id]],marker='o' if r.phenotype=='DH' else 'D',edgecolors='#17212b',linewidths=1.2 if r.selected_four else .6,depthshade=False)
 title,unit,slug=FEATURES[feature]
 fig.suptitle(f'{title}: {len(cs)} fixed model constellations',y=.975,fontsize=15,fontweight='bold')
 fig.text(.5,.935,'30-s rectangular input  |  ε = 0.1 s⁻¹  |  original cumulative model  |  fixed intrinsic parameters',ha='center',fontsize=10)
 norm=norm_for(feature);fig.canvas.draw();positions={}
 for _,r in cs.iterrows():
  px,py,_=proj3d.proj_transform(r.gate_midpoint_mM,r.log10_gKir,r.log10_alpha1_over_alpha2,ax.get_proj())
  positions[r.display_id]=fig.transFigure.inverted().transform(ax.transData.transform((px,py)))
 # Screen-space ribbons: the actual 3-D point is NOT displaced along a parameter axis.
 mids=cs.display_id.tolist();split=np.median([positions[m][0] for m in mids]);sides=[[],[]]
 for mid in mids:sides[0 if positions[mid][0]<=split else 1].append(mid)
 for side,ms in enumerate(sides):
  ms.sort(key=lambda m:positions[m][1],reverse=True)
  ys=np.linspace(.78,.27,len(ms)) if len(ms)>2 else np.linspace(.74,.42,len(ms))
  for mid,yy in zip(ms,ys):
   xx=.018 if side==0 else .818;ww=.030;hh=.018
   vals=g[g.display_id.eq(mid)].set_index('bath_target_mM').loc[[5,10,15,20,25]]
   target=(xx+5*ww+.002,yy+hh*.5) if side==0 else (xx-.002,yy+hh*.5)
   line=ConnectionPatch(positions[mid],target,coordsA=fig.transFigure,coordsB=fig.transFigure,
                        color=COL[mid],alpha=.28,linewidth=.65,zorder=4)
   fig.add_artist(line)
   fig.text(xx,yy+.028,'●',color=COL[mid],fontsize=13,va='center')
   region=cs.set_index('display_id').loc[mid,'phenotype'];star=' *' if cs.set_index('display_id').loc[mid,'selected_four'] else ''
   fig.text(xx+.016,yy+.028,f'{mid} · {region}{star}',fontsize=9,va='center',fontweight='bold')
   for j,(B,row) in enumerate(vals.iterrows()):
    v=row[feature];face=CMAP(norm(v)) if np.isfinite(v) else '#dedede'
    rect=Rectangle((xx+j*ww,yy),ww-.002,hh,transform=fig.transFigure,facecolor=face,edgecolor='white',linewidth=.6)
    fig.add_artist(rect)
    if not np.isfinite(v):fig.text(xx+(j+.45)*ww,yy+hh*.5,'×',ha='center',va='center',fontsize=9,color='#4b5563')
    elif feature=='Tau_decay_s' and row.fit_below_R2_0p9_flag:
     fig.text(xx+(j+.47)*ww,yy+hh*.5,'/',ha='center',va='center',fontsize=10,color='white')
 for xx in [.018,.818]:
  fig.text(xx,.863,'Five squares: B = 5, 10, 15, 20, 25 mM',fontsize=7.6)
  fig.text(xx,.842,'εB = 0.5, 1, 1.5, 2, 2.5 mM/s',fontsize=7.6)
 cax=fig.add_axes([.29,.12,.42,.022]);cb=fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap=CMAP),cax=cax,orientation='horizontal')
 set_cb_ticks(cb,norm)
 cb.set_label(f'{title} ({unit})'+(' — logarithmic colour scale' if isinstance(norm,LogNorm) else ''))
 fig.text(.5,.033,'Point colour = model identity; square colour = kinetic value. Ribbons are annotations, not additional parameter positions.',ha='center',fontsize=8.4)
 fig.text(.5,.013,'* Previously selected joint-pharmacology example. Grey × = unavailable metric; / = log-fit R² < 0.90 (value retained).',ha='center',fontsize=8.3)
 return save(fig,f'{subset}_3D_{slug}','3D identity + feature ribbon',feature,subset+' models; cumulative; epsilon .1/s; pulse')


def heatmap(feature,form='cumulative',kind='pulse',eps=.1):
 g=chosen(kind,eps,form);mat=g.pivot(index='display_id',columns='bath_target_mM',values=feature).reindex(ORDER)[[5.,10.,15.,20.,25.]]
 fig=plt.figure(figsize=(8.4,8.6));ax=fig.add_axes([.21,.16,.60,.69]);norm=norm_for(feature,kind,eps)
 im=ax.imshow(np.ma.masked_invalid(mat.to_numpy()),aspect='auto',cmap=CMAP,norm=norm,interpolation='nearest')
 title,unit,slug=FEATURES[feature];fig.suptitle(title+' across loading',y=.974,fontweight='bold',fontsize=15)
 stim='30-s rectangular input' if kind=='pulse' else '180-s uninterrupted elevated reservoir'
 fig.text(.5,.933,f'{stim} | ε={eps:g} s⁻¹ | {form.replace("_"," ")}',ha='center',fontsize=10)
 fig.text(.5,.900,'One fixed parameter-based row order in every panel; * = one of the four joint-pharmacology examples',ha='center',fontsize=8)
 labels=[m+(' *' if C.set_index('display_id').loc[m,'selected_four'] else '') for m in ORDER]
 ax.set_yticks(np.arange(20),labels);ax.set_xticks(np.arange(5),[f'{b*eps:g}' for b in [5,10,15,20,25]])
 ax.set_xlabel('εB (mM/s) — source coefficient, not net influx');ax.set_ylabel('Model identity',labelpad=9)
 ax.set_xticks(np.arange(-.5,5,1),minor=True);ax.set_yticks(np.arange(-.5,20,1),minor=True);ax.grid(which='minor',color='white',linewidth=1);ax.tick_params(which='minor',bottom=False,left=False)
 for tick,mid in zip(ax.get_yticklabels(),ORDER):tick.set_color('#202830');tick.set_fontweight('bold')
 for i,mid in enumerate(ORDER):ax.scatter(-.67,i,s=30,color=COL[mid],edgecolor='#30353b',linewidth=.35,clip_on=False)
 for i,mid in enumerate(ORDER):
  for j,B in enumerate([5.,10.,15.,20.,25.]):
   v=mat.loc[mid,B]
   if not np.isfinite(v):text='×';colour='#51555a'
   else:
    text=f'{v:.2f}' if abs(v)<100 else f'{v:.0f}';colour='white' if float(norm(v))<.50 else '#151b20'
    if feature=='Tau_decay_s':
     rr=g[g.display_id.eq(mid)&g.bath_target_mM.eq(B)].iloc[0]
     if rr.fit_below_R2_0p9_flag:text+='†'
   ax.text(j,i,text,ha='center',va='center',fontsize=8.3,color=colour)
 # Parameter-cluster boundary, derived before response inspection.
 cseq=C.set_index('display_id').loc[ORDER,'parameter_cluster'].to_numpy()
 for i in range(1,20):
  if cseq[i]!=cseq[i-1]:ax.axhline(i-.5,color='#23282d',linewidth=1.7)
 cax=fig.add_axes([.85,.21,.025,.56]);cb=fig.colorbar(im,cax=cax);set_cb_ticks(cb,norm);cb.set_label(unit+(' (log colour)' if isinstance(norm,LogNorm) else ''))
 fig.text(.5,.095,'B = 5, 10, 15, 20, 25 mM from left to right. The observation ends 180 s after input onset.',ha='center',fontsize=8.5)
 foot='×: no valid post-stimulus fit interval. †: log-fit R² < 0.90; see direct t1/e and fit-quality panels.' if feature=='Tau_decay_s' else 'Endpoint values are not asserted equilibria. Model-cell spread is not animal-level uncertainty.'
 fig.text(.5,.065,foot,ha='center',fontsize=8.2)
 return save(fig,f'heatmap_{slug}_{kind}_eps{eps:g}_{form}','fixed-row load map',feature,'twenty models')


def response_curves(feature,subset='four'):
 g=PRIMARY[PRIMARY.selected_four] if subset=='four' else PRIMARY
 fig=plt.figure(figsize=(8.8,5.6));ax=fig.add_axes([.12,.20,.65,.64])
 for mid in C.display_id:
  q=g[g.display_id.eq(mid)].sort_values('bath_target_mM')
  if q.empty:continue
  selected=bool(C.set_index('display_id').loc[mid,'selected_four'])
  ax.plot(q.input_product_mM_per_s,q[feature],'-o',markersize=4 if selected else 3,
          linewidth=2 if selected else .9,color=COL[mid],alpha=1 if selected else .8,label=mid+(' *' if selected else ''))
 ax.set(xlabel='εB (mM/s); ε=0.1 s⁻¹',ylabel=FEATURES[feature][0]+' ('+FEATURES[feature][1]+')')
 ax.set_xticks([.5,1,1.5,2,2.5]);ax.grid(alpha=.18)
 ax.legend(loc='upper left',bbox_to_anchor=(1.015,1.02),ncol=1 if subset=='four' else 2,fontsize=8,frameon=False)
 fig.suptitle(FEATURES[feature][0]+': fixed-cell load response',fontsize=14,fontweight='bold',y=.96)
 fig.text(.5,.90,'30-s rectangular input; 150-s post-input observation; original cumulative formulation',ha='center',fontsize=9)
 fig.text(.5,.08,'Lines connect tested loads only; they are not a fitted response law. Gaps preserve unavailable metrics.',ha='center',fontsize=8.8)
 return save(fig,f'{subset}_curves_{FEATURES[feature][2]}','per-model load response',feature,subset+' models')


def parameter_heatmap():
 columns=['gate_midpoint_mM','log10_gKir','log10_alpha1_over_alpha2'];a=C[columns].to_numpy();z=(a-a.mean(0))/a.std(0)
 zs=pd.DataFrame(z,index=C.display_id,columns=columns).loc[ORDER]
 fig=plt.figure(figsize=(7.6,8));ax=fig.add_axes([.20,.22,.56,.61])
 im=ax.imshow(zs,aspect='auto',cmap='coolwarm',vmin=-2.5,vmax=2.5)
 ax.set_yticks(range(20),[m+(' *' if C.set_index('display_id').loc[m,'selected_four'] else '') for m in ORDER])
 ax.set_xticks(range(3),['T50\n(linear)','gKir\n(log10)','α1/α2\n(log10)'])
 for tick,mid in zip(ax.get_yticklabels(),ORDER):tick.set_color('#202830');tick.set_fontweight('bold')
 for i,mid in enumerate(ORDER):ax.scatter(-.67,i,s=30,color=COL[mid],edgecolor='#30353b',linewidth=.35,clip_on=False)
 for i,mid in enumerate(ORDER):
  row=C.set_index('display_id').loc[mid]
  for j,k in enumerate(['gate_midpoint_mM','gKir_native','alpha1_over_alpha2']):
   ax.text(j,i,f'{row[k]:.3g}',ha='center',va='center',fontsize=8.5,color='white' if abs(zs.iloc[i,j])>1.4 else '#151b20')
 ax.axhline(5.5,color='black',linewidth=1.3)
 fig.suptitle('Parameter constellations: geometry before kinetics',fontsize=14,fontweight='bold',y=.965)
 fig.text(.5,.905,'Colour = standardized coordinate; numbers = original coordinate values.',ha='center',fontsize=9)
 cax=fig.add_axes([.82,.27,.027,.48]);cb=fig.colorbar(im,cax=cax);cb.set_label('Standardized coordinate')
 fig.text(.5,.115,'Ward order uses only T50, log gKir and log(α1/α2), not DH/VH labels or K responses.',ha='center',fontsize=9)
 fig.text(.5,.078,'These are projections of full parameterizations; coupling, absolute conversion, geometry and leak also vary.',ha='center',fontsize=8.5)
 return save(fig,'parameter_coordinates_ordered','parameter geometry','T50;gKir;alpha1/alpha2','twenty models')


def response_vector_heatmap():
 ids=C.sort_values('response_row_order').display_id.tolist();cols=[];values=[]
 for mid in C.display_id:
  g=PRIMARY[PRIMARY.display_id.eq(mid)].set_index('bath_target_mM').loc[[10,15,20,25]]
  values.append(np.r_[g.Ko_peak_mM,g.Ko_end_mM,g.t1e_s])
 a=np.array(values);z=(a-a.mean(0))/a.std(0);df=pd.DataFrame(z,index=C.display_id).loc[ids]
 fig=plt.figure(figsize=(9.8,8));ax=fig.add_axes([.13,.20,.72,.65]);im=ax.imshow(df,aspect='auto',cmap='coolwarm',vmin=-2.5,vmax=2.5)
 ax.set_yticks(range(20),[m+(' *' if C.set_index('display_id').loc[m,'selected_four'] else '') for m in ids])
 for tick,mid in zip(ax.get_yticklabels(),ids):tick.set_color(COL[mid]);tick.set_fontweight('bold')
 ax.set_xticks(range(12),['10','15','20','25']*3);ax.set_xlabel('Bath concentration B (mM), within each feature block')
 for v in [3.5,7.5]:ax.axvline(v,color='white',linewidth=3)
 for x,txt in [(1.5,'Peak K'),(5.5,'K at 180 s'),(9.5,'Direct t1/e')]:ax.text(x,-1,txt,ha='center',fontsize=10,fontweight='bold')
 cax=fig.add_axes([.89,.27,.018,.51]);fig.colorbar(im,cax=cax).set_label('Per-column standardized response')
 fig.suptitle('Kinetic similarity is not identical to parameter proximity',fontsize=14,fontweight='bold',y=.963)
 fig.text(.5,.919,'Independent response-based row order: 12 complete features, no imputed decay values.',ha='center',fontsize=9)
 fig.text(.5,.09,'B=5 mM is excluded here because several fractional-recovery metrics are unresolved; it remains in the primary maps.',ha='center',fontsize=8.4)
 return save(fig,'response_vectors_ordered','response clustering','peak/end/t1e at B10..25','twenty models; primary protocol')


def version_difference(feature):
 a=chosen(form='cumulative').pivot(index='display_id',columns='bath_target_mM',values=feature).reindex(ORDER)
 b=chosen(form='generic_7200s').pivot(index='display_id',columns='bath_target_mM',values=feature).reindex(ORDER)
 mat=b-a;v=np.nanmax(abs(mat.to_numpy()));v=max(v,1e-9)
 fig=plt.figure(figsize=(8,8));ax=fig.add_axes([.17,.16,.63,.67]);cm=plt.get_cmap('coolwarm').copy();cm.set_bad('#ddd')
 im=ax.imshow(np.ma.masked_invalid(mat),aspect='auto',cmap=cm,vmin=-v,vmax=v)
 ax.set_yticks(range(20),ORDER);ax.set_xticks(range(5),['0.5','1','1.5','2','2.5']);ax.set_xlabel('εB (mM/s); ε=0.1 s⁻¹')
 for i in range(20):
  for j in range(5):
   if not np.isfinite(mat.iloc[i,j]):ax.text(j,i,'×',ha='center',va='center')
 fig.suptitle(FEATURES[feature][0]+': generic minus cumulative',fontsize=13,fontweight='bold',y=.96)
 fig.text(.5,.90,'Identical intrinsic parameters and input; generic memory = 7,200 s',ha='center',fontsize=9)
 cax=fig.add_axes([.85,.22,.025,.56]);fig.colorbar(im,cax=cax).set_label('Difference ('+FEATURES[feature][1]+')')
 fig.text(.5,.07,'Differences quantify this matched experiment; they do not establish global formulation equivalence.',ha='center',fontsize=8.4)
 return save(fig,'version_difference_'+FEATURES[feature][2],'model-form sensitivity',feature,'twenty models')


def dendrogram_plot(space):
 tree=pd.read_csv(O/f'{space}_linkage.csv').to_numpy();fig=plt.figure(figsize=(10,5));ax=fig.add_axes([.09,.22,.86,.58])
 dendrogram(tree,labels=C.display_id.tolist(),ax=ax,color_threshold=0,above_threshold_color='#3d4852',leaf_rotation=0,leaf_font_size=9)
 for tick in ax.get_xticklabels():tick.set_color(COL[tick.get_text()]);tick.set_fontweight('bold')
 ax.set_ylabel('Ward linkage distance')
 fig.suptitle(('Parameter' if space=='parameter' else 'Kinetic-response')+' similarity tree',fontsize=15,fontweight='bold',y=.96)
 fig.text(.5,.88,'Geometric summary of this finite model ensemble; no biological clustering claim.',ha='center',fontsize=10)
 return save(fig,space+'_dendrogram','descriptive Ward tree',space,'twenty fixed models')


def merge(paths,dest,title):
 doc=fitz.open()
 for p in paths:
  src=fitz.open(p);doc.insert_pdf(src)
 doc.set_metadata({'title':title,'subject':'Data-grounded fixed-model constellation atlas; no interpolated response surfaces'})
 doc.save(R/dest,deflate=True);doc.close()


def main():
 four=[];twenty=[];hm=[];supp=[]
 for feature in ['Ko_peak_mM','Ko_end_mM','Tau_decay_s']:
  four.append(glyphs(feature,'four'));twenty.append(glyphs(feature,'twenty'))
  hm.append(heatmap(feature));supp.append(response_curves(feature,'four'));supp.append(response_curves(feature,'twenty'))
 hm+=[heatmap('t1e_s'),heatmap('gate_max0_30'),parameter_heatmap(),response_vector_heatmap()]
 supp+=[heatmap('evoked_amplitude_mM'),heatmap('tau_fit_R2'),heatmap('sham_subtracted_end_mM'),dendrogram_plot('parameter'),dendrogram_plot('response')]
 for feature in ['Ko_peak_mM','Ko_end_mM','Tau_decay_s']:supp.append(version_difference(feature))
 # Sustained comparisons are kept separate: no post-stimulus tau is invented.
 for ep in [.003,1.]:
  for feature in ['Ko_peak_mM','Ko_end_mM']:supp.append(heatmap(feature,kind='sustained',eps=ep))
 merge(four,'Four_Model_3D_Constellations.pdf','Four joint-pharmacology model constellations')
 merge(twenty,'Twenty_Model_3D_Constellations.pdf','Twenty CONTROL-qualified model constellations')
 merge(hm,'Twenty_Model_Load_Response_Maps.pdf','Fixed-coordinate, variable-input response maps')
 merge(supp,'K_Constellation_Supplement.pdf','Kinetic QC, input and formulation sensitivity')
 pd.DataFrame(manifest).to_csv(F/'figure_manifest.csv',index=False)
 (F/'identity_colours.json').write_text(json.dumps(COL,indent=2))
 print(f'Generated {len(manifest)} separate plots. No simulations or feature extraction were run.')

if __name__=='__main__':main()
