#!/usr/bin/env python3
"""Optional nonproof witness proposal: numerical eigensolver -> sparse INTEGER candidate.
The proof uses certify_pi_flux_exact.py, which ONLY imports integer data and verifies it.
"""
from pathlib import Path
import json, numpy as np
from scipy.linalg import eigh
from certify_pi_flux_exact import pi_integer_hamiltonian, monomial_mat, monomial_action,exact_rayleigh
from fractions import Fraction
A,B=pi_integer_hamiltonian()
H=(np.asarray(A,dtype=float)+1j*np.asarray(B,dtype=float))/2
S=monomial_mat(monomial_action('S'))
val,vec=eigh(H)
P=2*np.eye(66,dtype=np.int64)-S-S@S
u=vec[:,0]
# Find a compact vector with integer entries and certified small error.
for n in range(5,67):
 mask=np.argsort(-abs(u))[:n]
 vr=np.zeros(66,dtype=np.int64);vi=np.zeros(66,dtype=np.int64)
 vr[mask]=np.round(np.real(u[mask])*10000).astype(np.int64)
 vi[mask]=np.round(np.imag(u[mask])*10000).astype(np.int64)
 wr=P@vr;wi=P@vi
 if not (np.any(wr) or np.any(wi)):continue
 q=exact_rayleigh(A,B,wr,wi,Fraction(-107,25))
 if q<0:
  print('support size',int(np.count_nonzero(vr+1j*vi)),'projected',int(np.count_nonzero(wr+1j*wi)),'Rayleigh',q,'origin e0',val[0])
  out={'method':'Numerical proposal ONLY; all claims independently integer-verified','integer_sparse_vector':[[int(i),int(vr[i]),int(vi[i])] for i in np.nonzero(vr+1j*vi)[0]]}
  dest=Path(__file__).resolve().parent.parent/'results/pi_projected_witness.json'
  dest.write_text(json.dumps(out,indent=2)+'\n')
  print('written',dest)
  break
else:
 raise RuntimeError('No sparse integer witness found')
