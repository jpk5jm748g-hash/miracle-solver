#!/usr/bin/env python3
"""Three-axis twisted Peierls torus: bipartite and U(1) covariance audit."""
from pathlib import Path
import json
import numpy as np
from scipy.linalg import expm
ROOT=Path(__file__).resolve().parents[1]
Lx,Ly,Lz=4,2,2
N=Lx*Ly*Lz
coords=[(x,y,z) for x in range(Lx) for y in range(Ly) for z in range(Lz)]
index={c:i for i,c in enumerate(coords)}
t=(.61,.52,.41)
q=(-1,1,-1)
K=np.zeros((N,N),complex)
links={}
for x,y,z in coords:
    for a in range(3):
        dd=[x,y,z]; LL=(Lx,Ly,Lz)[a]
        seam=dd[a]==LL-1
        dd[a]=(dd[a]+1)%LL
        phase=(.17*y,.19*z,.11*x)[a]
        h=-t[a]*(q[a] if seam else 1)*np.exp(1j*phase)
        i=index[(x,y,z)]; j=index[tuple(dd)]
        K[i,j]+=h
        K[j,i]+=np.conj(h)
        links[(x,y,z,a)]=h
D=np.diag([(-1)**(x+y+z) for x,y,z in coords])
res1=np.linalg.norm(D@K@D+K)
res2=np.linalg.norm(K-K.conj().T)
assert res1<1e-13 and res2<1e-13
# Flux Wilson along periodic x-loop at y=1,z=0: explicit nontrivial U(1) and Z2
wilson=np.prod([links[(x,1,0,0)]/abs(links[(x,1,0,0)]) for x in range(Lx)])
expected=-np.exp(1j*.17*1*Lx)
assert abs(wilson-expected)<1e-13
# Gauge-covariance check of 3-layer single-particle Hubbard auxiliary-field B
rng=np.random.default_rng(20261120)
g=np.diag(np.exp(1j*rng.uniform(-.6,.6,size=N)))
K2=g@K@g.conj().T
E=expm(-.23*K); E2=expm(-.23*K2)
B=np.eye(N,dtype=complex); B2=np.eye(N,dtype=complex)
for k in range(3):
    d=np.exp(.12*rng.normal(size=N))
    B=E@(d[:,None]*B)
    B2=E2@(d[:,None]*B2)
res3=np.linalg.norm(B2-g@B@g.conj().T)
z1=np.linalg.det(np.eye(N)+B); z2=np.linalg.det(np.eye(N)+B2)
res4=abs(z2-z1)/max(1.,abs(z1),abs(z2))
assert res3<5e-12 and res4<5e-13
out={"lattice":[Lx,Ly,Lz],"sites":N,"all_three_direction_hopping_nonzero":True,
    "Z2_seams":list(q),"wilson_x_real":float(wilson.real),"wilson_x_imag":float(wilson.imag),
    "Wilson_expected_real":float(expected.real),"Wilson_expected_imag":float(expected.imag),
    "bipartite_residual":float(res1),"hermiticity_residual":float(res2),
    "three_slice_gauge_covariance_residual":float(res3),"gauge_invariant_determinant_relative_residual":float(res4)}
(ROOT/'results/gram_3d_geometry.json').write_text(json.dumps(out,indent=2))
print(json.dumps(out,indent=2))
print('PASS full 3-axis twisted torus gauge and bipartite interface')
