#!/usr/bin/env python3
"""Floating-point design only; exact rational certificate is separate."""
import numpy as np
from scipy.optimize import minimize
from pathlib import Path
import json
D=Path(__file__).resolve().parents[1]/'data'
# t=1/(xi+1), z=2t. v=d(log f)/dxi=-p+b*t+t^2 W(z), b=R/p-1.
# Expand the radial numerator after cancelling t^0,t^1 analytically.
def optimize(R,l,p,n=4):
    z=(1-np.cos(np.linspace(0,np.pi,121)))/2;t=z/2;y=z
    B=np.array([z**k for k in range(n)]).T; Bd=np.array([0*z]+[k*z**(k-1) for k in range(1,n)]).T
    b=R/p-1
    def values(a):
        w=B@a[:n];wd=Bd@a[:n];u=b+t*w
        # v=-p+t*u, v_t=b+2*t*w+2*t*t*wd
        rad=(1-2*t)*(u*u-2*p*w-b-2*t*w-2*t*t*wd)+2*(1-t)*u-2*R-p*p+2*p
        # Coefficients t^-2 and t^-1 cancel identically since b=R/p-1;
        # the remaining constant from -2p*b/t*(1-2t) is +4p*b.
        rad+=4*p*b
        w=B@a[n:2*n];wd=Bd@a[n:2*n];ang=(1-y)*((2*l+1)*w+2*y*wd+y*w*w)-2*(l+y*w)+p*p*y
        return rad,ang
    def f(a):return a[-2]+a[-1]
    def con(a):r,s=values(a);return np.r_[a[-2]-r,a[-1]-s]
    a=np.zeros(2*n+2);a[n]=p*p/(3+2*l);r,s=values(a);a[-2]=max(r);a[-1]=max(s)
    out=minimize(f,a,constraints={'type':'ineq','fun':con},method='SLSQP',options={'maxiter':200,'ftol':1e-10})
    return out.x,out.fun,float(min(con(out.x)))
if __name__=='__main__':
    results=[]
    for R in (1.35,1.4011,1.45):
      for l in (0,1):
        lo,hi=(1.,1.3) if l==0 else (.65,.95)
        for i in range(13):
            p=(lo+hi)/2;a,f,r=optimize(R,l,p)
            if f<0 and r>-1e-7:hi=p
            else:lo=p
        p=np.ceil((hi+.00012)*1e6)/1e6;a,f,r=optimize(R,l,p)
        row=dict(R=str(R),l=l,p=format(p,'.6f'),radial=[format(x,'.12g') for x in a[:4]],angular=[format(x,'.12g') for x in a[4:8]],sample_sum=float(f),sample_slack=r,energy=-2*p*p/R**2)
        results.append(row);print(row,flush=True)
        (D/'v8_prolate_design.json').write_text(json.dumps(results,indent=2))
