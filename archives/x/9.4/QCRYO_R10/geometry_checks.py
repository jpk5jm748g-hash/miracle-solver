#!/usr/bin/env python3
"""Finite periodic convolution and exchange projection checks."""
import numpy as np,json
from pathlib import Path
L=(4,5,6); rng=np.random.default_rng(260112); v=rng.normal(size=L)+1j*rng.normal(size=L)
J=np.zeros(L); J[0,0,0]=.3
for a in range(3):
    for t in [-1,1]:
        k=[0,0,0]; k[a]=t%L[a]; J[tuple(k)]=.08*(a+1)
out=np.zeros_like(v)
for k in np.ndindex(*L):
    if J[k]: out+=J[k]*np.roll(v,k,axis=(0,1,2))
fft=np.fft.ifftn(np.fft.fftn(J)*np.fft.fftn(v)); res=float(np.max(abs(out-fft))); assert res<1e-12
U=np.array([[0,1],[1,0]]); P=(np.eye(2)+U)/2; M=(np.eye(2)-U)/2; S=.7*np.eye(2)+.15*U; d=np.array([[.01,0],[0,0]])
parity=float(np.linalg.norm(P@S@M,2)); pert=float(np.linalg.norm(P@(S+d)@M,2)); assert parity<1e-12 and pert<=np.linalg.norm(d,2)
# Twist check: plane wave odd sector obtains sign reversal after one loop.
n=np.arange(-5,6); twist=float(np.max(abs(np.exp(1j*(2*n+1)*np.pi)+1))); assert twist<1e-12
r={'T3_grid':L,'FFT_convolution_residual':res,'spectral_norm':float(np.max(abs(np.fft.fftn(J)))),'balanced_parity_mixing':parity,'perturbed_parity_mixing':pert,'perturbation_norm':float(np.linalg.norm(d,2)),'Mobius_twist_residual':twist}
Path(__file__).with_name('geometry_checks.json').write_text(json.dumps(r,indent=2)); print(r)
