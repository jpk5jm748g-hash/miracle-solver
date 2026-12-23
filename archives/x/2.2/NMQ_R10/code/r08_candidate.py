"""Floating point candidate search only; exact certification is separate."""
import numpy as np
from scipy.optimize import minimize
from pathlib import Path
import json
from numba import njit
@njit
def objective(knots, delta, sub):
    w,x,y,z=1.,0.,0.,0.
    h=3/(len(knots)-1); dt=h/sub
    for i in range(len(knots)-1):
        for j in range(sub):
            p=(j+.5)/sub; u=knots[i]*(1-p)+knots[i+1]*p
            a=u*dt/2;b=delta*dt/2;r=np.sqrt(a*a+b*b)
            c=np.cos(r); k=np.sin(r)/r if r>0 else 1.;a*=k;b*=k
            w,x,y,z=c*w-a*x-b*z,c*x+a*w-b*y,c*y+b*x-a*z,c*z+b*w+a*y
    return ((1+x)**2+y*y)/4

def run():
    results=[]; prior=np.array([0,.5063,1.5063,2,1.5063,.5063,0])
    for n in [12,24,48]:
        h=3/n
        def knots(p): return np.r_[0,p[:-1],0]
        def en(p):
            k=knots(p);return h*np.sum(k[:-1]**2+k[:-1]*k[1:]+k[1:]**2)/3
        def f(p): return np.array([objective(knots(p),d,16) for d in (0.,.6)])
        k=np.interp(np.linspace(0,3,n+1),np.linspace(0,3,len(prior)),prior)
        r=minimize(lambda p:-p[-1], np.r_[k[1:-1],.93],method='SLSQP',bounds=[(0,2)]*(n-1)+[(0,1)],constraints=[{'type':'ineq','fun':lambda p:4.3-en(p)},{'type':'ineq','fun':lambda p:2*h-np.abs(np.diff(knots(p)))},{'type':'ineq','fun':lambda p:f(p)-p[-1]}],options={'maxiter':200,'ftol':1e-10})
        prior=knots(r.x)
        den=19200000; v=np.floor(prior*.999999*den+1e-8).astype('int64')
        k=v/den;p=np.r_[k[1:-1],0.]
        results.append(dict(n=n,den=den,numerators=v.tolist(),energy=en(p),estimates=[objective(k,d,256) for d in (0.,.6)],optimizer_success=bool(r.success),message=str(r.message)))
        print(n,r.success,r.message,results[-1]['energy'],results[-1]['estimates'],flush=True)
    (Path(__file__).resolve().parents[1]/'data/r08_candidates.json').write_text(json.dumps(results,indent=2)+'\n')
if __name__=='__main__':run()
