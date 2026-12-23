#!/usr/bin/env python3
"""Independent 3D T3 repulsive, magnetic Peierls + Z2 twists, same-spin symmetry check."""
import json, numpy as np
from scipy.linalg import expm
from pathlib import Path

L=(4,4,4); N=np.prod(L); D=np.diag([(-1)**sum(x) for x in np.ndindex(*L)])
coords=list(np.ndindex(*L)); index={x:i for i,x in enumerate(coords)}
K=np.zeros((N,N),complex); flux=np.array([.22,-.13,.07]); twists=(-1,1,-1)
for i,x in enumerate(coords):
    for a in range(3):
        y=list(x);y[a]=(x[a]+1)%L[a];j=index[tuple(y)]
        phase=flux[a]+0.04*np.sin((1+a)*x[(a+1)%3]+.31*x[(a+2)%3])
        seam=twists[a] if x[a]==L[a]-1 else 1
        val=-0.19*seam*np.exp(1j*phase)
        K[i,j]=val;K[j,i]=np.conjugate(val)
KD=-D@K@D
assert np.linalg.norm(KD-K)<1e-12
U=np.array([.55+.01*(i%7) for i in range(N)])
beta=.72;M=3;tau=beta/M;lam=np.arccosh(np.exp(tau*U/2))
rng=np.random.default_rng(18112026)
T=expm(-tau*K)
maxerr=0.;minw=float('inf')
for trial in range(6):
    s=rng.choice([-1,1],size=(M,N))
    Bu=np.eye(N,dtype=complex); Bd=np.eye(N,dtype=complex)
    for sl in s:
        Bu=(T@np.diag(np.exp(lam*sl)))@Bu
        Bd=(T@np.diag(np.exp(-lam*sl)))@Bd
    du=np.linalg.det(np.eye(N)+Bu);dd=np.linalg.det(np.eye(N)+Bd)
    S=float(np.sum(s*lam))
    paired=np.exp(-S)*abs(du)**2
    prod=du*dd
    err=abs(prod-paired)/max(1,abs(paired))
    maxerr=max(maxerr,err);minw=min(minw,paired)
    assert err<2e-11
output={'lattice':'4x4x4','N':int(N),'M':M,'beta':beta,'nonzero_hopping_axes':3,'seam_Z2':twists,'complex_plaquette_phases':True,'Kdown_Kup_norm':float(np.linalg.norm(KD-K)),
        'max_paired_DQMC_relative_error':float(maxerr),'minimum_paired_weight_over_trials':float(minw),'number_of_random_field_trials':6}
path=Path(__file__).resolve().parent.parent/'results'/'torus_3d_repulsive.json';path.write_text(json.dumps(output,indent=2)+'\n')
print(json.dumps(output,indent=2))
