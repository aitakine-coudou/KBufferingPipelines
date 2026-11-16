from __future__ import annotations
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root
from scipy.linalg import null_space


def integrate(rhs,z0,t_eval,args=(),rtol=1e-8,atol=1e-10,method='LSODA'):
    sol=solve_ivp(lambda t,z: rhs(t,z,*args),(float(t_eval[0]),float(t_eval[-1])),np.asarray(z0,float),t_eval=np.asarray(t_eval,float),rtol=rtol,atol=atol,method=method,max_step=max(1.0,float(np.median(np.diff(t_eval)))))
    if not sol.success: raise RuntimeError(sol.message)
    return sol.y.T


def fd_jac(fun,x,rel=1e-6):
    x=np.asarray(x,float); f0=np.asarray(fun(x),float); J=np.empty((len(f0),len(x)))
    for j in range(len(x)):
        h=rel*max(1.0,abs(x[j])); xp=x.copy(); xm=x.copy(); xp[j]+=h; xm[j]-=h
        J[:,j]=(np.asarray(fun(xp))-np.asarray(fun(xm)))/(2*h)
    return J


def transverse_eigs(J,v):
    v=np.asarray(v,float); Q=null_space(v.reshape(1,-1))
    Jr=Q.T@J@Q
    return np.linalg.eigvals(Jr)


def dedupe_roots(roots,tol=1e-5):
    out=[]
    for r in roots:
        if all(np.linalg.norm(r-q)>tol*(1+np.linalg.norm(q)) for q in out): out.append(r)
    return out


def multistart_roots(fun,seeds,res_tol=1e-7):
    roots=[]
    for s in seeds:
        try:
            rr=root(fun,np.asarray(s,float),method='hybr',options={'maxfev':1200})
            if rr.success and np.linalg.norm(fun(rr.x))<res_tol and np.all(np.isfinite(rr.x)):
                roots.append(rr.x)
        except Exception:
            pass
    return dedupe_roots(roots)


def pseudo_arclength(F,u0,u1,n_steps=60,ds=None,newton_tol=1e-9):
    """Basic pseudo-arclength for F(u)=0 with dimension n-1, u includes parameter."""
    u0=np.asarray(u0,float); u1=np.asarray(u1,float); pts=[u0.copy(),u1.copy()]
    if ds is None: ds=np.linalg.norm(u1-u0)
    for _ in range(n_steps-2):
        t=pts[-1]-pts[-2]; t=t/np.linalg.norm(t); pred=pts[-1]+ds*t
        def aug(u): return np.r_[F(u),np.dot(u-pred,t)]
        rr=root(aug,pred,method='hybr',options={'maxfev':800})
        if not rr.success or np.linalg.norm(aug(rr.x))>newton_tol: break
        pts.append(rr.x)
    return np.asarray(pts)
