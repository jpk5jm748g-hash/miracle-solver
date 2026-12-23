#!/usr/bin/env python3
"""Full local phonon-mode spinful half-filled cube. Float replay + analytic cutoff.
The initial state is the stored electronic eigenvector candidate times phonon vacuum;
no assertion of the interacting electron-phonon ground state or interval ODE error.
"""
import math,json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from verify_r6 import model,ground,ham
OUT=Path('results');n=8;T=2.;g=.01;Om=1.;tau=.4;omega=11.538314;U=12.
def main():
    m=model((2,2,2),4,4,U=U,twists=[np.pi/2]*3);d=m['dim'];e,p,gres=ground(ham(m,0));p/=np.linalg.norm(p)
    X=np.array([[(u>>j&1)+(v>>j&1)-1 for j in range(n)] for u,v in m['states']],float)
    D=m['D']; hc=m['hc'];hs=m['hs'];hu=m['Hu'];tper=m['Tper'];base=m['base'];p0=np.zeros((d,9),complex);p0[:,0]=p
    def phase(t,amp):
        z=t-T/2;s=np.sin(np.pi*t/T);ss=s*s;env=np.exp(-z*z/(2*tau*tau));c=np.cos(omega*z)
        return amp*env*ss*c,amp*env*((2*s*np.cos(np.pi*t/T)*np.pi/T-z/tau**2*ss)*c-omega*ss*np.sin(omega*z))
    def ep(p):
        out=np.empty_like(p);out[:,0]=g*np.sum(X*p[:,1:],axis=1);out[:,1:]=g*X*p[:,0,None];return out
    def ph(p):
        out=np.zeros_like(p);out[:,1:]=Om*p[:,1:];return out
    def exp(p,v):return float(np.vdot(p,v).real)
    def components(p):return np.array([exp(p,hc@p+tper@p),exp(p,hu@p),exp(p,ph(p)),exp(p,ep(p))])
    def run(amp,tol,step):
        def rhs(t,y):
            p=y[:-1].reshape(d,9);a,ad=phase(t,amp);c=hc@p;s=hs@p;z=base@p+np.cos(a)*c+np.sin(a)*s+ph(p)+ep(p)
            return np.r_[-1j*z.ravel(),complex(ad*exp(p,-np.sin(a)*c+np.cos(a)*s))]
        sol=solve_ivp(rhs,(0,T),np.r_[p0.ravel(),0j],method='DOP853',rtol=tol,atol=tol/100,max_step=step);assert sol.success
        pf=sol.y[:-1,-1].reshape(d,9);delta=components(pf)-components(p0);W=float(sol.y[-1,-1].real);prob=np.sum(abs(pf)**2,axis=1)
        result=dict(amplitude=amp,tol=tol,max_step=step,D_initial=float(D@np.sum(abs(p0)**2,axis=1)),D_final=float(D@prob),S_final=float(m['S']@prob),C_final=float(m['C']@prob),delta_energy_components=delta.tolist(),work=W,ledger_residual=float(delta.sum()-W),norm_residual=float(abs(np.vdot(pf,pf).real-1)),phonon_population=float(np.sum(abs(pf[:,1:])**2)),steps=len(sol.t))
        assert abs(result['ledger_residual'])<1e-6 and result['norm_residual']<1e-7;print(result,flush=True);return result,pf
    p1,v1=run(.42,3e-9,.04);p2,v2=run(.42,3e-11,.025);q1,w1=run(0.,3e-9,.04);q2,w2=run(0.,3e-11,.025)
    a=math.sqrt(n)*g*T;single=a**3/3+a**4/4;dd=p2['D_final']-q2['D_final'];diff=2*single
    out=dict(dimension=d*9,electronic_dimension=d,phonon_modes=n,global_cutoff=1,initial_ground_candidate_residual=gres,initial_state='normalized electronic ground candidate tensor local vacuum, g present from t=0',U=U,g=g,Omega=Om,omega=omega,tau=tau,T=T,pump=p2,no_pump=q2,pump_coarse=p1,no_pump_coarse=q1,replay_state_distance_pump=float(np.linalg.norm(v1-v2)),replay_state_distance_no_pump=float(np.linalg.norm(w1-w2)),D_difference=dd,D_difference_cutoff_bound=diff,cutoff_only_lower=dd-diff,all_assertions_passed=True)
    assert dd>diff and out['replay_state_distance_pump']<1e-6 and out['replay_state_distance_no_pump']<1e-6
    (OUT/'r8_spinful.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2),flush=True)
if __name__=='__main__':main()
