"""Finite-cutoff nonlinear terminal projection cancellation (not future stability).
Linear unstable left eigenvector of the same quadrature ODE is used, no fitted damping.
"""
import json,math
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from reproduce_v5 import charge
P=Path(__file__).resolve().parent

def solve(K=24,N=24,T=.25,q=6.,source_amplitude=.02,tol=2e-10):
    x,w=leggauss(N);r=K*(x+1)/2;wr=K*w/2;rr,cc=np.meshgrid(r,x,indexing='ij');wt=(wr[:,None]*w[None,:]*rr**2/(4*np.pi**2)).ravel()
    kz=(rr*cc).ravel();M=np.sqrt(1+rr**2*(1-cc**2)).ravel();om0=np.hypot(M,kz);num=len(kz);c=1-charge(K,q)
    B=2*q*wt*M/(c*om0);D=-q*M/om0**2
    pole=brentq(lambda s:float(np.sum(B*D/(s*s+4*om0**2)))-1,0,1000,xtol=1e-12)
    lx=pole*B/(pole*pole+4*om0**2);ly=-2*om0*lx/pole
    ev_res=max(np.max(abs(2*om0*ly+B-pole*lx)),np.max(abs(-2*om0*lx-pole*ly)),abs(np.dot(D,lx)-pole))
    def go(a):
        # Base pulse and independent signed correction waveform. Both vanish at endpoints.
        def src(t):return source_amplitude*np.sin(np.pi*t/T)**6+a*np.sin(np.pi*t/T)**6*np.cos(2*np.pi*t/T)
        def rhs(t,Y):
            (x,y,zeta)=Y[:3*num].reshape(3,num);u,E,W=Y[-3:];p=kz+u;om=np.hypot(M,p);d=-M*q*E/om**2;j=2*q*np.dot(wt,p/om*zeta-M/om*x)
            return np.r_[np.stack([-2*om*y+d*(1-zeta),2*om*x,d*x]).ravel(),q*E,(-j-src(t))/c,-E*src(t)]
        sol=solve_ivp(rhs,(0,T),np.zeros(3*num+3),method='DOP853',rtol=tol,atol=tol/100,t_eval=np.linspace(0,T,101));assert sol.success
        er=[]
        for Y in sol.y.T:
            xx,yy,zz=Y[:3*num].reshape(3,num);u,E,W=Y[-3:];om=np.hypot(M,kz+u);er.append(abs(.5*c*E*E+2*np.dot(wt,om*zz)-W))
        xx,yy,zz=sol.y[:3*num,-1].reshape(3,num);E=sol.y[-2,-1];mode=E+lx@xx+ly@yy
        return dict(amplitude=a,terminal_unstable_projection=float(mode),terminal_E=float(E),max_ledger_residual=float(max(er)))
    zero=go(0.); root=brentq(lambda a:go(a)['terminal_unstable_projection'],-1.,1.,xtol=2e-12);fit=go(root)
    assert abs(fit['terminal_unstable_projection'])<1e-9 and ev_res<1e-10
    return dict(K=K,N=N,T=T,q=q,linear_pole=pole,left_eigenvector_residual=float(ev_res),uncorrected=zero,corrected=fit)
if __name__=='__main__':
    r=[solve(K=K,N=N) for K,N in [(12,20),(24,24),(48,34)]];r.append(solve(K=24,N=36,tol=2e-12));out=dict(scope='Finite canonical cutoff and radial/angular quadrature; cancellation of projection on linearized unstable mode only at T, not exact bounded nonlinear future.',runs=r);(P/'compensation_v9.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
