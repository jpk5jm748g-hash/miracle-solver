#!/usr/bin/env python3
"""Floating-point independent Gaussian phase spectrum diagnostics (NOT an exact proof)."""
import json
from pathlib import Path
import numpy as np
rows=[]
for d in range(2,13):
 t=1/(4*d);eta=np.exp(1j*np.pi/(2*d))
 z=np.array([t**(j*j)*eta**j for j in range(d)],complex)
 z/=np.linalg.norm(z)
 P=np.outer(z,np.conj(z));A=np.zeros((d,d),complex)
 b=[]
 for p in range(d):
  for q in range(d):
   U=np.zeros((d,d),complex)
   for j in range(d):U[(j+p)%d,j]=np.exp(2j*np.pi*q*j/d)
   c=np.trace(U.conj().T@P)
   b.append(c)
   if (p,q)!=(0,0): A+=(c/abs(c))*U
 assert np.max(np.abs(A-A.conj().T))<1e-8
 eig=np.linalg.eigvalsh(A)
 dmin=-eig[0];rpos=1/dmin
 r=1/(2*(d*d-1))
 Q=(np.eye(d)+r*A)/d
 assert np.linalg.eigvalsh(Q)[0]>0
 assert abs(np.trace(Q)-1)<1e-9
 assert abs(np.trace(Q@Q)-(1+(d*d-1)*r*r)/d)<1e-9
 assert abs(np.trace(A@A)-d*(d*d-1))<1e-8
 assert dmin >= np.sqrt(d+1)-1e-8
 rows.append({'d':d,'min_eigenvalue_A':float(eig[0]),
              'positive_r_max':float(rpos),'sic_r_target':float(1/np.sqrt(d+1)),
              'spectral_deficit':float(dmin-np.sqrt(d+1)),
              'norm_Gram_nonidentity_c':len(b)-1})
out=Path(__file__).resolve().parents[1]/'certificates'/'r5_gaussian_phase_spectrum_numeric.json'
out.write_text(json.dumps({'status':'FLOATING POINT DIAGNOSTIC','rows':rows},indent=2))
print(json.dumps(rows,indent=2))
