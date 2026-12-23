#!/usr/bin/env python3
"""Exact rational resource and bound certification; internal arithmetic, no external solver.
The Jones/Maxwell matrix checks below are separate float diagnostics.
"""
from fractions import Fraction as F
import json, math, platform
from pathlib import Path

# Exact R4 edge and nonperiodic extension rounded bounds.
# sqrt(2) < 283/200, used with outward rounding.
assert F(283,200)**2 > 2
lo=F(295,1000)+F(283,16000)
hi=F(365,1000)-F(283,16000)
a,b=F(99,100),F(101,100)
assert lo**2*(b/a)/(a*a*F(95,100)) < F(328,1000)**2
assert hi**2*(a/b)/(b*b*F(105,100)) > F(332,1000)**2
# Material tolerance e = 3 expm1(pi*delta/2) bounded by geometric series.
x=F(22,7)*F(1,1000)/2
E=3*x/(1-x); tau=E+E*E
assert E < F(473,100000)
assert tau < F(476,100000)
assert 1-E*E > F(999977,1000000)
assert (1-tau)**2 > F(9905,10000)
assert (1-10*tau)**2 > F(907,1000)
# Bandwidth |u-1| <= 1e-4, oscillator pencil perturbation.
w=F(1,10000); h=w*(F(9,2)+w)
deps=24*h/(3*(3-h))
y=F(22,7)*(3*w+(1+w)*deps/2)
eband=3*y/(1-y); tband=eband+eband**2
assert tband < F(86,10000)
# Finite exact resource design: optimize normalized goodput 2*pi*R.
q=F(1,1000); target=F(3,100); g=F(1,100); D=F(1,100)
xi=F(99,100)**2*F(199,200); Ktot=F(10); Amax=F(30); Pmax=F(15); Bmax=F(3,2)
rows=[]; infeasible=0
for ell in range(10):
    n=3**ell; nodes=(n-1)//2
    A=n+F(nodes,2); cost=n+F(nodes,5)
    if A>Amax:break
    # Strict monotonicity of goodput throughout feasible interval.
    assert (1+2**(ell+1))*target < 1
    for M in range(1,int(Amax/A)+1):
        K=Ktot/(M*n)
        def fail(B):
            p=1-xi*K*K/((K+g)**2+(B+2*D)**2)
            for _ in range(ell):p=q+(1-q)*(3*p*p-2*p**3)
            return p
        cap=min(Bmax,Pmax/(M*cost))
        if fail(F(0))>target:
            infeasible+=1;continue
        if fail(cap)<=target: low=high=cap
        else:
            low,high=F(0),cap
            for _ in range(40):
                mid=(low+high)/2
                if fail(mid)<=target:low=mid
                else:high=mid
            assert fail(low)<=target<fail(high)
        lower=M*low*(1-fail(low))
        # If root lies in interval, p(root)>=p(low), so this is rigorous.
        upper=M*high*(1-fail(low))
        rows.append(dict(ell=ell,M=M,n=n,area=M*A,energy=cost,K=K,blo=low,bhi=high,glo=lower,ghi=upper))
rows.sort(key=lambda r:r['glo'],reverse=True)
best=rows[0]; runner=max(r['ghi'] for r in rows[1:]);assert (best['ell'],best['M'])==(1,1)
assert best['glo']>runner
assert F(92178298,10**8)<best['blo']<=best['bhi']<F(92178299,10**8)
assert F(89412949,10**8)<best['glo']<=best['ghi']<F(89412950,10**8)
# Numerical checks are NOT a proof of Chern degree or uniform transfer.
import numpy as np
from scipy.linalg import expm
sx=np.array([[0,1],[1,0]],complex); sy=np.array([[0,-1j],[1j,0]],complex); sz=np.diag([1.,-1.]); I=np.eye(2); Z=np.zeros((2,2)); J=np.array([[0.,-1.],[1.,0.]])
Q=np.block([[I,I],[I,-I]])/np.sqrt(2)
max_eps=max_ref=max_trans=max_flux=0.
for a1 in np.linspace(0,2*np.pi,11,endpoint=False):
    for a2 in np.linspace(0,2*np.pi,11,endpoint=False):
        d=np.array([np.sin(a1),np.sin(a2),-1+np.cos(a1)+np.cos(a2)])
        d/=np.linalg.norm(d); nx,ny,nz=d
        Dm=nx*sx+ny*sy+nz*sz
        K=6.5*I-2.5*(nx*sx+nz*sz); G=2.5*ny*J
        eps=I+24*np.linalg.inv(K-I-1j*G)
        max_eps=max(max_eps,np.linalg.norm(eps-(6.5*I+2.5*Dm),2))
        P=Q.T@expm(1j*np.pi*np.block([[Z,I],[eps,Z]]))@Q
        A,B,C,D=P[:2,:2],P[:2,2:],P[2:,:2],P[2:,2:]
        r=-np.linalg.solve(D,C); t=A+B@r
        max_ref=max(max_ref,np.linalg.norm(r,2)); max_trans=max(max_trans,np.linalg.norm(t+Dm,2))
        max_flux=max(max_flux,np.linalg.norm(t.conj().T@t+r.conj().T@r-I,2))
assert max(max_eps,max_ref,max_trans,max_flux)<1e-12
out=dict(scope='Exact rational bounds; separate floating-point checks, no fabricated-chip data.',python=platform.python_version(),numpy=np.__version__,
 nonperiodic_gap=[.328,.332],tensor_error=.001,transfer_bound=float(E),transmission_matrix_bound=float(tau),lossless_survival_lower=float(1-E*E),passive_survival_lower=float((1-tau)**2),ten_photon_fidelity_lower=float((1-10*tau)**2),bandwidth_fraction=.0001,band_matrix_error_upper=float(tband),
 design=dict(feasible=len(rows),infeasible=infeasible,winner={k:float(v) if isinstance(v,F) else v for k,v in best.items()},winner_rational={k:str(v) for k,v in best.items() if k not in ['glo','ghi']},runner_up_upper=float(runner),all_candidates=[{k:float(v) if isinstance(v,F) else v for k,v in r.items()} for r in rows]),
 float_maxwell=dict(samples=121,max_tensor_error=max_eps,max_reflection=max_ref,max_transmission_error=max_trans,max_flux_error=max_flux))
Path('verification_R5.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({k:v for k,v in out.items() if k!='design'},indent=2));print('DESIGN',json.dumps({k:v for k,v in out['design'].items() if k!='all_candidates'},indent=2));print('PASS: exact arithmetic and distinct floating-point checks')
