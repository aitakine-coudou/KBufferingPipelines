"""Plot saved results only. Each chart has its own Matplotlib figure;
vector PDFs are composed afterwards. No ODE calls, fit changes or custom colours.
"""
from pathlib import Path
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import fitz,json,hashlib
R=Path(__file__).resolve().parents[1];O=R/'outputs';F=R/'figures';P=F/'panels';P.mkdir(exist_ok=True,parents=True)
M=pd.read_csv(O/'protocol_comparison_metrics.csv');DI=pd.read_csv(O/'cumulative_generic_differences.csv')
A=R/'previous_audit/K_Recovery_Balance_Diagnostic';OLD=pd.read_csv(A/'outputs/diagnostic_trajectories.csv.gz')
COLS=['D1','D2','D3','V1']
plt.rcParams.update({'font.size':9,'axes.titlesize':10,'axes.labelsize':9,'legend.fontsize':7,'xtick.labelsize':8,'ytick.labelsize':8,'pdf.fonttype':42})
manifest=[]
def get(mid,kind='pulse',B=25,eps=.1,tau=np.inf):
 return pd.read_csv(O/'protocol_traces'/f'{mid}_{kind}_B{B:g}_eps{eps:g}_tau{tau:g}.csv.gz')
def save(fig,name,w=3.5,h=2.7):
 fig.set_size_inches(w,h);fig.tight_layout(pad=.8);p=P/(name+'.pdf');fig.savefig(p);plt.close(fig);return p

def axes_time(ax,title,xlim=(-5,180),ylabel=r'$K_o$ (mM)',off=True):
 ax.set(title=title,xlabel='Time from input onset (s)',ylabel=ylabel,xlim=xlim)
 if off:ax.axvline(30,ls=':',lw=1,label='Input ends at 30 s')
 else:ax.axvline(30,ls=':',lw=1,label='30-s reference; input stays on')

def combine(name,panels,title,cols=2):
 n=len(panels);rows=int(np.ceil(n/cols));w=7;h=.45+2.7*rows
 doc=fitz.open();pg=doc.new_page(width=72*w,height=72*h)
 pg.insert_text((12,18),title,fontsize=12,fontname='hebo')
 for i,p in enumerate(panels):
  x=3.5*(i%cols);y=.4+2.7*(i//cols)
  with fitz.open(p) as src:pg.show_pdf_page(fitz.Rect(x*72,y*72,(x+3.5)*72,(y+2.7)*72),src,0)
  pg.insert_text((x*72+3,y*72+9),chr(65+i),fontsize=11,fontname='hebo')
 target=F/(name+'.pdf');doc.save(target,deflate=True);doc.close()
 with fitz.open(target) as d:d[0].get_pixmap(matrix=fitz.Matrix(1.7,1.7)).save(F/(name+'.png'))
 manifest.append(dict(name=name,title=title,panels=[str(p.relative_to(R)) for p in panels],file=str(target.relative_to(R)),sha256=hashlib.sha256(target.read_bytes()).hexdigest()))
 return target

# Figure 1: distinguish a time-window test from an asymptotic regime.
p=[]
for eps,label in [(1.,'Strong replenishment'),(.003,'Weak replenishment')]:
 fig,ax=plt.subplots()
 for mid in COLS:
  d=get(mid,'sustained',25,eps,np.inf);ax.plot(d.t_s,d.Ko,label=mid,lw=1.4)
 axes_time(ax,f'{label}; cumulative',off=False);ax.legend(loc='best',fontsize=6.4,title=rf'$B=25$ mM; $\epsilon={eps:g}$ s$^{{-1}}$',title_fontsize=7)
 p.append(save(fig,'F1_'+label.replace(' ','_')))
for kind,eps,title in [('sustained',1.,'D3: continuing supply'),('pulse',.1,'D3: finite supply')]:
 fig,ax=plt.subplots();d=get('D3',kind,25,eps,np.inf);d=d[d.t_s>=0]
 ax.plot(d.t_s,1000*d.source,label=r'Reservoir supply $\epsilon(B-K_o)$')
 ax.plot(d.t_s,1000*d.beta*d.Jt,label=r'ECS uptake $\beta J_t$')
 ax.axhline(0,lw=.6,ls='--');axes_time(ax,title,ylabel='Model-normalized rate (mM/s)',off=kind=='pulse')
 ax.legend(fontsize=6.4);p.append(save(fig,'F1_balance_'+kind))
fig,ax=plt.subplots();z=M[(M.kind=='pulse')&np.isinf(M.tau_s)&(M.bath_target_mM==25)]
req=pd.read_csv(O/'recruitment_prerequisites.csv').set_index('display_id')
for mid in COLS:
 g=z[z.display_id==mid].sort_values('eps_per_s');ax.plot(g.eps_per_s,g.gate30,'o-',label=mid,ms=4)
ax.axhline(.75,ls=':',lw=1,label='75% recruitment');ax.set(xscale='log',xlabel=r'$\epsilon$ (s$^{-1}$)',ylabel=r'Recruitment at 30 s',title='Recruitment reached during the train',ylim=(-.04,1.04));ax.legend(fontsize=6.5)
p.append(save(fig,'F1_recruitment_budget'))
fig,ax=plt.subplots();di=DI[DI.kind=='pulse']
for tau in [300,7200]:
 g=di[di.tau_s==tau].groupby('bath_target_mM').max_Ko_difference_mM.max();ax.plot(g.index,g,'o-',ms=4,label=rf'Generic $\tau_s={tau:g}$ s vs cumulative')
ax.set(xlabel='Target bath during train (mM)',ylabel=r'Maximum $|\Delta K_o|$ (mM)',title='Version difference over 180 s',xticks=[5,10,15,20,25]);ax.legend(fontsize=6.3)

p.append(save(fig,'F1_version_effect'))
combine('Figure_A_Model_Versions_and_Balance',p,'A. Model version, supply and recruitment are different controls')

# Figure 2: main pulse example, preserving all four cells.
p=[]
for tau,title in [(np.inf,'Cumulative model'),(7200.,'Generic model, 7200-s memory')]:
 fig,ax=plt.subplots()
 for mid in COLS:
  d=get(mid,'pulse',25,.1,tau);ax.plot(d.t_s,d.Ko,lw=1.4,label=mid)
 axes_time(ax,title);ax.legend(fontsize=6.5)
 ax.text(.03,.94,r'$B=25$ mM for 30 s; $\epsilon=0.1$ s$^{-1}$',transform=ax.transAxes,va='top',fontsize=7)
 p.append(save(fig,'F2_curves_'+str(tau)))
fig,ax=plt.subplots()
for mid in COLS:
 d=get(mid,'pulse',25,.1,np.inf);ax.plot(d.t_s,d.gate,label=mid)
axes_time(ax,'Cumulative: recruitment during/after input',xlim=(-2,80),ylabel=r'Recruitment $\chi(T)$');ax.set_ylim(-.04,1.04);ax.legend(fontsize=6.5)
p.append(save(fig,'F2_gate'))
fig,ax=plt.subplots()
for mid in COLS:
 g=M[(M.display_id==mid)&(M.kind=='pulse')&(M.eps_per_s==.1)&np.isinf(M.tau_s)].sort_values('bath_target_mM')
 ax.plot(g.bath_target_mM,g.K_peak_mM,'o-',label=mid,ms=4)
ax.set(xlabel='Target bath during train (mM)',ylabel=r'Peak above pre-input level (mM)',title='Predicted peak versus input',xticks=[5,10,15,20,25]);ax.legend(fontsize=7)
p.append(save(fig,'F2_peak'))
fig,ax=plt.subplots()
for mid in COLS:
 g=M[(M.display_id==mid)&(M.kind=='pulse')&(M.eps_per_s==.1)&np.isinf(M.tau_s)].sort_values('bath_target_mM')
 ax.plot(g.bath_target_mM,g.DecayTime_75_25_s,'o-',label=mid,ms=4)
ax.set(xlabel='Target bath during train (mM)',ylabel='75-25% decay interval (s)',title='Observed recovery intervals',xticks=[5,10,15,20,25]);ax.legend(fontsize=7)
ax.text(.03,.06,'Unobserved crossing is not imputed',transform=ax.transAxes,va='top',fontsize=7)
p.append(save(fig,'F2_decay'))
fig,ax=plt.subplots()
for mid in COLS:
 g=M[(M.display_id==mid)&(M.kind=='pulse')&(M.eps_per_s==.1)&np.isinf(M.tau_s)].sort_values('bath_target_mM')
 ax.plot(g.bath_target_mM,g.EF,'o-',label=mid,ms=4)
ax.set(xlabel='Target bath during train (mM)',ylabel='EF = decay interval / rise interval',title='Balance metric under a fixed protocol',xticks=[5,10,15,20,25]);ax.legend(fontsize=7)
p.append(save(fig,'F2_EF'))
combine('Figure_B_Thirty_Second_Protocol',p,'B. Finite input separates recruitment and post-input recovery')

# Figure 3: same dose, different temporal source; actual baseline and exchange effects.
p=[]
fig,ax=plt.subplots()
for kind,label in [('pulse','Uniform'),('frontloaded','Front-loaded'),('backloaded','Back-loaded')]:
 d=get('D1',kind,10,.1,np.inf);ax.plot(d.t_s,d.q_excess_mM_per_s,label=label)
axes_time(ax,'Same prescribed dose: 15.6 mM',xlim=(-2,45),ylabel='Prescribed excess source (mM/s)');ax.legend(fontsize=7)
p.append(save(fig,'F3_inputs'))
for mid in ['D1','V1']:
 fig,ax=plt.subplots()
 for kind,label in [('pulse','Uniform'),('frontloaded','Front-loaded'),('backloaded','Back-loaded')]:
  d=get(mid,kind,10,.1,np.inf);ax.plot(d.t_s,d.Ko,label=label)
 axes_time(ax,mid+': unchanged intrinsic parameters',xlim=(-5,100));ax.legend(fontsize=7)
 p.append(save(fig,'F3_inputshape_'+mid))
fig,ax=plt.subplots();kinds=['frontloaded','pulse','backloaded']
for mid in COLS:
 g=M[(M.display_id==mid)&M.kind.isin(kinds)&(M.bath_target_mM==10)&(M.eps_per_s==.1)&np.isinf(M.tau_s)].set_index('kind')
 ax.plot(range(3),[g.loc[k,'EF'] for k in kinds],'o-',label=mid,ms=4)
ax.set(xticks=range(3),xticklabels=['Front-loaded','Uniform','Back-loaded'],ylabel='EF',yscale='log',title='EF is sensitive to input timing');ax.legend(fontsize=7)
p.append(save(fig,'F3_shapeEF'))
fig,ax=plt.subplots()
for mid in COLS:
 d=pd.read_csv(O/'source_pulse_traces'/f'{mid}_source_q0.52_eps0.003_tauinf.csv.gz');ax.plot(d.t_s,d.Ko,label=mid)
axes_time(ax,'Separate release and basal exchange');ax.text(.03,.94,r'$q=0.52$ mM/s; $\epsilon=0.003$ s$^{-1}$',transform=ax.transAxes,va='top',fontsize=7);ax.legend(fontsize=7)
p.append(save(fig,'F3_explicit_source'))
fig,ax=plt.subplots()
for mid in COLS:
 d=get(mid,'no_load',4.8,.1,np.inf);ax.plot(d.t_s,d.Ko,label=mid)
ax.set(xlabel='Time from input onset (s)',ylabel=r'$K_o$ (mM)',title='No-load controls reveal initial relaxation',xlim=(-5,180));ax.legend(fontsize=6.4)
p.append(save(fig,'F3_baseline'))
combine('Figure_C_Input_Timing_and_Metrics',p,'C. Input timing and buffering jointly determine waveform metrics')

# Supplement 1: cumulative all-bath long comparison (not experimental timescale).
p=[]
for mid in COLS:
 fig,ax=plt.subplots()
 for B in [5,10,15,20,25]:
  d=pd.read_csv(O/'cumulative_long'/f'{mid}_cumulative_B{B:g}_weak.csv.gz');ax.plot(d.t_ms/3_600_000,d.Ko,label=f'{B} mM',lw=1)
 ax.set(xlabel='Time (h)',ylabel=r'$K_o$ (mM)',title=f'{mid}: cumulative, uninterrupted weak source',xlim=(0,10));ax.legend(ncol=2,fontsize=6.5)
 p.append(save(fig,'S1_'+mid))
combine('Supplement_S1_Cumulative_All_Baths',p,'S1. Long-time limiting analysis; not a physiological-duration trace')

# Supplement 2: lambda feedback and physical rather than bookkeeping relaxation.
p=[]
for mid in ['D1','D3']:
 fig,ax=plt.subplots()
 c=pd.read_csv(O/'cumulative_long'/f'{mid}_cumulative_B25_weak.csv.gz');ax.plot(c.t_ms/1000,c.Ko,label='Cumulative',lw=1.5)
 for tau,style in [(300,'--'),(7200,':')]:
  g=OLD[(OLD.display_id==mid)&(OLD.eps_per_ms==3e-6)&(OLD.B_mM==25)&(OLD.tau_s==tau)].sort_values('t_ms').drop_duplicates('t_ms')
  ax.plot(g.t_ms/1000,g.Ko,ls=style,lw=1.2,label=rf'Generic $\tau_s={tau}$ s')
 ax.set(xlabel='Time (s)',ylabel=r'$K_o$ (mM)',title=mid+': memory changes sustained recruitment',xlim=(0,15000));ax.legend(fontsize=6.5)
 p.append(save(fig,'S2_memory_'+mid))
fig,ax=plt.subplots();r=pd.read_csv(O/'stationary_physical_timescales.csv');ba=ax.bar(r.display_id,r.physical_frozen_gate_slow_time_s);ax.bar_label(ba,fmt='%.1f',padding=2,fontsize=8)
ax.set(ylabel='Slow physical mode time (s)',title='Physical relaxation near the flow balance',ylim=(0,235));ax.text(.02,.96,'7200-s bookkeeping mode is decoupled here',transform=ax.transAxes,va='top',fontsize=7)
p.append(save(fig,'S2_physical_modes'))
fig,ax=plt.subplots();q=pd.read_csv(O/'post_off_flux_budgets.csv');q=q[(q.eps_per_s==.1)&np.isinf(q.tau_s)&(q.bath_target_mM==15)].set_index('display_id').loc[COLS]
x=np.arange(4)
ax.bar(x-.18,q.reservoir_fraction,.36,label='Reservoir exchange');ax.bar(x+.18,q.local_fraction,.36,label='Local membrane uptake');ax.axhline(0,ls=':',lw=1)
ax.set(xticks=x,xticklabels=COLS,ylabel='Fraction of net 75-25% decline',title='Signed contributions to recovery');ax.legend(fontsize=7)

p.append(save(fig,'S2_recovery_budgets'))
combine('Supplement_S2_Recruitment_and_Recovery',p,'S2. Recruitment memory and extracellular recovery must be separated')

# Supplement 3: all finite-bath cumulative traces, not only a favourable one.
p=[]
for mid in COLS:
 fig,ax=plt.subplots()
 for B in [5,10,15,20,25]:
  d=get(mid,'pulse',B,.1,np.inf);ax.plot(d.t_s,d.Ko,label=f'{B} mM',lw=1)
 axes_time(ax,mid+': complete five-load pulse family');ax.legend(ncol=2,fontsize=6.4)
 p.append(save(fig,'S3_'+mid))
combine('Supplement_S3_Finite_Input_All_Baths',p,'S3. Complete cumulative-model input family at 0.1 per second exchange')

# Supplement 4: intermediate supply offers earlier adaptation but different endpoints.
p=[]
for mid in COLS:
 fig,ax=plt.subplots()
 for tau,label,style in [(np.inf,'Cumulative','-'),(300.,'Generic 300 s','--'),(7200.,'Generic 7200 s',':')]:
  d=pd.read_csv(O/'intermediate_sustained_600s'/f'{mid}_sustained600_eps0.1_tau{tau:g}.csv.gz')
  ax.plot(d.t_s,d.Ko,label=label,ls=style,lw=1.2)
 ax.axvline(30,ls=':',lw=.7,label='30-s reference; input stays on')
 ax.set(xlabel='Time from input onset (s)',ylabel=r'$K_o$ (mM)',title=mid+': intermediate continuous replenishment',xlim=(-5,600))
 ax.legend(fontsize=6.4)
 p.append(save(fig,'S4_'+mid))
combine('Supplement_S4_Intermediate_Continuous',p,'S4. Intermediate supply changes timing and end concentration together')

# Assemble standalone main and supplementary figure PDFs.
for target,names in [('K_Dynamics_Main_Figures.pdf',[m['file'] for m in manifest[:3]]),('K_Dynamics_Supplementary_Figures.pdf',[m['file'] for m in manifest[3:]])]:
 doc=fitz.open()
 for fn in names:
  with fitz.open(R/fn) as q:doc.insert_pdf(q)
 doc.save(R/target,deflate=True)
(F/'figure_manifest.json').write_text(json.dumps(manifest,indent=2))
print('Generated three main and four supplementary figure pages from saved results only.')
