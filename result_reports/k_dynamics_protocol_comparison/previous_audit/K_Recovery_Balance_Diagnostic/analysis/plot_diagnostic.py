"""Plot the saved diagnostic only. No ODE calls; default Matplotlib colors.
Each chart is generated on its own axes; vector panels are composed afterward.
"""
from pathlib import Path
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import fitz
R=Path(__file__).resolve().parents[1];O=R/'outputs';F=R/'figures';P=F/'panels'
D=pd.read_csv(O/'dynamic_checks.csv');T=pd.read_csv(O/'diagnostic_trajectories.csv.gz')
plt.rcParams.update({'font.size':9,'axes.labelsize':9,'axes.titlesize':10,'legend.fontsize':7,'pdf.fonttype':42})
IDS=['D1','D2','D3','V1'];paths=[]
def save(fig,name,w=3.65,h=2.8):
 fig.set_size_inches(w,h);fig.tight_layout(pad=.8)
 p=P/(name+'.pdf');fig.savefig(p);plt.close(fig);return p

def timex(ax):
 ax.set_xscale('symlog',linthresh=10000)
 ax.set_xlim(0,36e6)
 ax.set_xticks([0,1e4,1e5,1e6,1e7]);ax.set_xticklabels(['0',r'$10^4$',r'$10^5$',r'$10^6$',r'$10^7$'])
 ax.set_xlabel('Time (ms; final point = 10 hours)')

def compose(name,panels,title,sub):
 doc=fitz.open();pg=doc.new_page(width=7.5*72,height=6.3*72)
 pg.insert_text((18,20),title,fontsize=12,fontname='hebo')
 pg.insert_text((18,36),sub,fontsize=8)
 for i,p in enumerate(panels):
  x=(i%2)*3.7+.05;y=(i//2)*2.8+.6
  pdff=fitz.open(p);rect=fitz.Rect(x*72,y*72,(x+3.65)*72,(y+2.8)*72);pg.show_pdf_page(rect,pdff,0)
  pg.insert_text((x*72+5,y*72+8),'ABCD'[i],fontsize=11,fontname='hebo')
 dest=F/(name+'.pdf');doc.save(dest);doc.close()
 d=fitz.open(dest);d[0].get_pixmap(matrix=fitz.Matrix(1.8,1.8),alpha=False).save(F/(name+'.png'))
 return dest

primary=T[T.group.eq('weaker_exchange_long_memory')]
for sid in IDS:
 fig,ax=plt.subplots();g=primary[primary.display_id.eq(sid)]
 for b,q in g.groupby('B_mM'):
  ax.plot(q.t_ms,q.Ko,label=f'{b:g} mM bath',linewidth=1.1)
 ax.set_ylabel(r'Predicted $K_o$ (mM)');ax.set_title(sid+(' (DH-like)' if sid.startswith('D') else ' (VH-like)'))
 ax.set_ylim(2.8,13.5);timex(ax);ax.legend(loc='best',ncol=2)
 paths.append(save(fig,'bath_family_'+sid))
f1=compose('Constant_Bath_Recovery_Trajectories',paths,'Same four intrinsic models; bath held on throughout','New diagnostic: epsilon = 0.003 /s; memory time = 7200 s. All tested bath levels shown; no claim of one shared baseline.')

paths=[]
fig,ax=plt.subplots()
for sid in IDS:
 g=T[T.display_id.eq(sid)&T.group.eq('high_load_same_epsilon')&np.isinf(T.tau_s)]
 h=T[T.display_id.eq(sid)&T.group.eq('high_load_same_epsilon')&T.tau_s.eq(300)]
 # A single call gives shared default color to each paired solid/dashed line.
 line=ax.plot(g.t_ms,g.Ko,linewidth=1.2,label=sid+' cumulative')[0]
 # No manual color assignment; one style legend and primary difference table carry correspondence.
 ax.plot(h.t_ms,h.Ko,linestyle='--',linewidth=.65,label=sid+' generic')
ax.set_xscale('symlog',linthresh=10000);ax.set(xlim=(0,900000),xlabel='Time (ms)',ylabel=r'$K_o$ (mM)',title='Strong supply: cumulative and generic')
ax.legend(fontsize=6,ncol=2)
paths.append(save(fig,'high_supply_cumulative_vs_generic'))
fig,ax=plt.subplots()
for sid in IDS:
 g=primary[primary.display_id.eq(sid)&primary.B_mM.eq(25)]
 ax.plot(g.t_ms,g.Ko,label=sid,linewidth=1.1)
ax.set(ylabel=r'$K_o$ (mM)',title='25 mM bath: recovery after weaker supply');timex(ax);ax.legend()
paths.append(save(fig,'matched_25mM_weak_supply'))
fig,ax=plt.subplots()
g=primary[primary.display_id.eq('D3')&primary.B_mM.eq(25)&primary.t_ms.ge(1e4)]
ax.plot(g.t_ms,1000*g.source,label='Bath replenishment')
ax.plot(g.t_ms,1000*g.beta*g.Jt,label='Local uptake (ECS-scaled)')
ax.plot(g.t_ms,1000*g.beta*g.Js,label='Distal transfer (ECS-scaled)')
ax.set(ylabel='Concentration rate (mM/s)',title='D3: export and throughflow balance');timex(ax);ax.legend(fontsize=6)
paths.append(save(fig,'D3_flux_balance'))
fig,ax=plt.subplots()
for tau in [np.inf,300,1800,7200]:
 q=T[T.display_id.eq('D3')&T.B_mM.eq(25)&T.eps_per_ms.eq(3e-6)&T.tau_s.eq(tau)]
 # Source groups are disjoint for each tau at this input.
 ax.plot(q.t_ms,q.Ko,label='Cumulative (lambda=0)' if np.isinf(tau) else f'Memory {tau:g} s',linewidth=1.1)
ax.set(ylabel=r'$K_o$ (mM)',title='D3: recruitment memory');timex(ax);ax.legend(fontsize=6)
paths.append(save(fig,'D3_memory_effect'))
f2=compose('Flux_Balance_and_Cumulative_Check',paths,'Why recovery depends on supply and recruitment','Solid/dashed comparisons retain the same intrinsic cells. The weaker-source test is not the original 5-25 mM/s protocol.')
# One combined standalone figure supplement.
doc=fitz.open()
for p in [f1,f2]:src=fitz.open(p);doc.insert_pdf(src)
doc.save(F/'Sustained_Bath_Recovery_Diagnostic.pdf')
print('Created two diagnostic figure pages from saved numerical results; no manuscript files changed.')
