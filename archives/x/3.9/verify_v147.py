#!/usr/bin/env python3
"""Independent finite-graph Hamiltonian-continuity checks and analytic spectral-bridge tests.

Numerics verify only local finite-dimensional algebra and explicit abstract spectra.
They do NOT prove mixing, DC finiteness, or a Fourier hydrodynamic limit.
"""
import json
from pathlib import Path
import numpy as np
from scipy.integrate import quad

rng = np.random.default_rng(14720261029)
results = []
count = 0
max_continuity_error = 0.0
max_weak_error = 0.0
max_parity_error = 0.0


def successors(N, twist):
    pts = [(i,j,k) for i in range(N) for j in range(N) for k in range(N)]
    ix = {x:n for n,x in enumerate(pts)}
    suc = np.zeros((N**3, 3), dtype=int)
    for n,(i,j,k) in enumerate(pts):
        ni, nj = (i+1,j) if i<N-1 else (0, (-j)%N if twist else j)
        suc[n,0] = ix[(ni,nj,k)]
        suc[n,1] = ix[(i,(j+1)%N,k)]
        suc[n,2] = ix[(i,j,(k+1)%N)]
    return pts,suc

for N in [3,4,5]:
    for twist in [False,True]:
        pts,suc = successors(N,twist)
        V=N**3
        for sample in range(12):
            q=rng.normal(size=V)
            p=rng.normal(size=V)
            nu=0.3+1.2*rng.random()
            Omega=0.4+1.7*rng.random()
            g = 0.0 if sample==0 else 0.03+0.8*rng.random()
            dp=-nu**2*q.copy()
            dh=p*(-nu**2*q)+nu**2*q*p
            outgoing=np.zeros(V)
            incoming=np.zeros(V)
            jw=[]
            for x in range(V):
                for a in range(3):
                    y=int(suc[x,a]); delta=q[y]-q[x]
                    W=Omega**2*delta+g*delta**3
                    dp[x]+=W; dp[y]-=W
                    J=-0.5*(p[x]+p[y])*W
                    jw.append((x,y,J))
                    outgoing[x]+=J;incoming[y]+=J
                    # half of every bond potential is assigned to each endpoint
                    hdot_bond=0.5*W*(p[y]-p[x])
                    dh[x]+=hdot_bond;dh[y]+=hdot_bond
            # remove the onsite potential contributions and add force * p
            dh += p*(dp + nu**2*q)
            divergence=outgoing-incoming
            err=float(np.max(np.abs(dh+divergence)))
            max_continuity_error=max(max_continuity_error,err)
            if err>5e-11: raise AssertionError(('continuity',N,twist,sample,err))
            count+=1

            phi=np.array([np.cos(2*np.pi*i/N)+0.3*np.cos(2*np.pi*j/N)+0.2*np.cos(2*np.pi*k/N)
                          for i,j,k in pts])
            lhs=float(np.dot(phi,dh)/V)
            rhs=float(sum(J*(phi[y]-phi[x]) for x,y,J in jw)/V)
            err=abs(lhs-rhs)
            max_weak_error=max(max_weak_error,err)
            if err>5e-11: raise AssertionError(('weak',N,twist,sample,err))
            count+=1

            # current is odd under reversal, H even
            gJ = sum(J for _,_,J in jw)
            gJreverse = -0.5*sum(((-p[x])+(-p[y]))*(Omega**2*(q[y]-q[x])+g*(q[y]-q[x])**3) for x,y,_ in jw)
            err=abs(gJ+gJreverse)
            max_parity_error=max(max_parity_error,err)
            if err>5e-11: raise AssertionError(('parity',N,twist,sample,err))
            count+=1

# Abstract positive spectral densities with fixed exact mass and second moment
m, d = 2.3,0.368
sigma=(d/m)**0.5
for alpha in [0.35,0.5,1.0,1.5,1.8]:
    a=sigma*((alpha+2)/alpha)**0.5
    coeff=m*alpha/(2*a**alpha)
    mass=2*coeff*a**alpha/alpha
    second=2*coeff*a**(alpha+2)/(alpha+2)
    if abs(mass-m)>1e-12 or abs(second-d)>1e-12: raise AssertionError('spectral moments')
    count+=2
    for eta in [0.02,0.005,0.001]:
        # Integrate over positive half line with the exact t-change of variables
        f=lambda t: t**(alpha-1)/(1+t*t)
        integral=quad(f,0,a/eta,epsabs=2e-11,epsrel=2e-11,limit=600,points=[1])[0]
        K=(m*alpha/a**alpha)*(eta**(alpha-1))*integral
        asym=(m*alpha*np.pi/(2*a**alpha*np.sin(np.pi*alpha/2)))*(eta**(alpha-1))
        if not (K>0 and K<=asym*(1+1e-8)): raise AssertionError(('Abel',alpha,eta))
        count+=1

report={
  'case':'V147 local Hamiltonian continuity and positive-measure IR examples',
  'tested_topologies':['periodic T3','reflected-monodromy quotient'],
  'N':[3,4,5],
  'random_states_per_size_topology':12,
  'total_passed_checks':count,
  'max_absolute_local_continuity_error':max_continuity_error,
  'max_absolute_weak_ledger_error':max_weak_error,
  'max_absolute_momentum_reversal_error':max_parity_error,
  'abstract_exponents':[.35,.5,1,1.5,1.8],
  'limitations':['finite-sample local algebra checks only',
                 'abstract spectral densities not claimed to be microscopic Hamiltonian spectra',
                 'no tests of thermodynamic time mixing or nonequilibrium Fourier hydrodynamics']
}
Path(__file__).with_name('V147_VERIFICATION.json').write_text(json.dumps(report,indent=2))
print(json.dumps(report,indent=2))
