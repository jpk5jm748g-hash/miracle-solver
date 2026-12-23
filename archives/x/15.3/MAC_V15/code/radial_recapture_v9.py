"""Local arithmetic check of a spherical-shell diffusion model; no measured parameters."""
import json, math
from pathlib import Path
import numpy as np
from scipy.integrate import solve_bvp
ROOT=Path(__file__).resolve().parents[1]
# Dimensionless radius a=1, b=5, D=1; lambda=q^2, kappa dimensionless.
a=1.; b=5.; D=1.; r=2.
def formula(x,q,kappa):
    L=b-a
    if q==0:
        ua=kappa/(kappa+D*(1/L+1/a))
        return ua*a*(b-x)/(x*L)
    ua=kappa/(kappa+D*(q/math.tanh(q*L)+1/a))
    return ua*a*np.sinh(q*(b-x))/(x*math.sinh(q*L))
rows=[]
for q in [0.,.5,1.]:
    for k in [1.,10.]:
        x=np.linspace(a,b,151)
        def fun(x,y):return np.vstack((y[1],q*q*y[0]-2*y[1]/x))
        def bc(ya,yb):return np.array([D*ya[1]-k*(ya[0]-1),yb[0]])
        s=solve_bvp(fun,bc,x,np.vstack(((b-x)/(b-a),-np.ones_like(x)/(b-a))),tol=1e-10,max_nodes=20000)
        assert s.success
        xx=np.linspace(a,b,501)
        err=float(np.max(np.abs(s.sol(xx)[0]-formula(xx,q,k))))
        assert err<1e-8
        rows.append(dict(q=q,kappa=k,contact=float(formula(a,q,k)),initial_r2=float(formula(r,q,k)),numerical_max_difference=err))
result=dict(provenance='Dimensionless illustrative shell; no pivaloyl reaction calibration. Analytic formula compared against scipy collocation; floating error is not a rigorous enclosure.',rows=rows,maximum_difference=max(x['numerical_max_difference'] for x in rows))
(ROOT/'results/radial_recapture_v9.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
