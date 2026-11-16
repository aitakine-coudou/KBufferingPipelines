from scalar_equilibrium import *
rows=[]
for _,m in inv.iterrows():
 print('\n',m.display_id,flush=True)
 for tau in [300,1800,7200]:
  for eps in [3e-5,1e-5,3e-6,1e-6]:
   p=params(m.sid,eps=eps,tau=tau)
   for c,y,e in scalar_roots(p):
    stable=max(e.real)<0
    rows.append(dict(display_id=m.display_id,tau_s=tau,eps_per_ms=eps,Ko=c['Ko'],Ka=c['Ka'],gate=c['gate'],Jt_per_ms=c['Jt'],stable=stable,eigmax_per_ms=max(e.real),residual=np.linalg.norm(rhs(0,y,p))))
    if stable:print(f"tau{tau} eps{eps:g}: Ko{c['Ko']:.6f} Ka{c['Ka']:.3f} chi{c['gate']:.5f}",flush=True)
pd.DataFrame(rows).to_csv(R/'outputs/epsilon_lambda_roots.csv',index=False)
