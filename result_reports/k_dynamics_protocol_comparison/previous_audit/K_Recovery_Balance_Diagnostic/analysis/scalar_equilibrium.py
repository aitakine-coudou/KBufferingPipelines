"""One-dimensional stationary-flow reduction of the supplied four-state model.
Not a new model: requires the supplied gk=0 inward-Kir branch. Every recovered
root is verified against the original full RHS and finite-difference Jacobian.
"""
from explore_equilibria import *
from scipy.special import lambertw
from scipy.optimize import brentq

def stationary_given_K(K,p,gate_mode='generic'):
 beta=p['wa']/p['wo'];ct=p['gt']*SIGMA/(p['wa']*F);cs=p['gs']*SIGMA/(p['wa']*F)
 B=p['options'].constant_bath_mM;J=p['eps']*(B-K)/beta
 if J<0:raise ValueError('This reduction restricts positive uptake under B>K')
 if p['gk']!=0:raise ValueError('Requires the archived gk=0 branch')
 Ireq=J/ct;a=Ireq/(p['gkir']*np.sqrt(K));dv=-a-19.2*float(lambertw((a/19.2)*np.exp(-a/19.2)).real)
 def evaluate(Ka):
  V=25.7*np.log(K/Ka)+dv;X=Ka-KA0;Y=K-KO0+beta*X
  lam=p['options'].lambda_s_per_s/1000
  S=-J/lam if lam>0 else 0.;T=X-S
  c=components([V,T,S,Y],0,p)
  return c,np.array([V,T,S,Y])
 def vbal(Ka):
  c,_=evaluate(Ka);return c['Igap']+c['Ileak']-Ireq
 Ka=brentq(vbal,1e-4,1e5,xtol=1e-10,rtol=1e-13)
 c,y=evaluate(Ka)
 Js=cs*c['X']*c['Igap'] if gate_mode=='fully_open' else c['Js']
 return Js-J,c,y

def scalar_roots(p,gate_mode='generic'):
 B=p['options'].constant_bath_mM
 ks=np.unique(np.r_[np.geomspace(.1,min(4,B),25),np.linspace(min(4,B*.9),B,250)])
 vals=[]
 for k in ks:
  try: vals.append(stationary_given_K(k,p,gate_mode)[0])
  except (ValueError,OverflowError): vals.append(np.nan)
 roots=[]
 for i in range(len(ks)-1):
  if vals[i]*vals[i+1]<0:
   k=brentq(lambda x:stationary_given_K(x,p,gate_mode)[0],ks[i],ks[i+1],xtol=1e-11,rtol=1e-13)
   _,c,y=stationary_given_K(k,p,gate_mode)
   ev=np.linalg.eigvals(jacobian(lambda z:rhs(0,z,p),y))
   roots.append((c,y,ev))
 return roots

if __name__=='__main__':
 rows=[]
 for _,m in inv.iterrows():
  p0=params(m.sid);G=.04*p0['Pkgap']*F*KA0;V0=(G*p0['Vs']+p0['gl']*p0['Vl'])/(G+p0['gl']);K0=KA0*np.exp(V0/25.7)
  print('\n',m.display_id,'zero-flow X=0:',K0)
  for ep in [1e-3,3e-4,1e-4,3e-5,1e-5,3e-6,1e-6,1e-7]:
   p=params(m.sid,eps=ep)
   for c,y,ev in scalar_roots(p):
    rec=dict(display_id=m.display_id,eps=ep,Ko=c['Ko'],Ka=c['Ka'],V=c['V'],T=c['T'],S=c['S'],gate=c['gate'],Jt=c['Jt'],Js=c['Js'],residual=np.linalg.norm(rhs(0,y,p)),eigmax=max(ev.real),Kzero=K0)
    rows.append(rec)
    print(f"eps{ep:g} K{c['Ko']:.7f} Ka{c['Ka']:.4f} gate{c['gate']:.5g} eig{max(ev.real):.3g} res{rec['residual']:.1g}")
 pd.DataFrame(rows).to_csv(R/'outputs/equilibrium_scan.csv',index=False)
