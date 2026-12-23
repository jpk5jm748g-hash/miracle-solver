#!/usr/bin/env python3
"""High precision discovery, followed by exact integer residual evaluation.
The Gauss--Newton steps are numerical. Only the fixed rational residual is certified.
"""
import json
from pathlib import Path
import mpmath as mp
from verify_r19_projections import variance_integer
root=Path(__file__).resolve().parents[1]
mp.mp.dps=115
D=10**100
old=json.loads((root/'certificates/r19_projection_diagnostics.json').read_text())
out=[]
for rec in old:
 d=rec['d']
 if d<7:continue
 z=[mp.mpc(x,y) for x,y in zip(rec['integer_real'],rec['integer_imag'])];piv=max(range(d),key=lambda j:abs(z[j]));z=[v/z[piv] for v in z]
 coords=[(j,k) for k in range(2) for j in range(d) if j!=piv]
 def evaluate(z,der=True):
  N=sum(abs(v)**2 for v in z);w=[v.conjugate() for v in z];rs=[];rows=[]
  for p in range(d):
   for k in range(d):
    delta=int(p==0)+int(k==0);C=mp.mpc(0);dc=[mp.mpc(0)]*(2*d)
    for j in range(d):
     a,b,c,e=j,(j+p)%d,(j+k)%d,(j+p+k)%d
     C+=z[a]*w[b]*w[c]*z[e]
     if der:
      for idx,conj,prod in ((a,False,w[b]*w[c]*z[e]),(b,True,z[a]*w[c]*z[e]),(c,True,z[a]*w[b]*z[e]),(e,False,z[a]*w[b]*w[c])):
       dc[idx]+=prod;dc[idx+d]+=( -1j if conj else 1j)*prod
    R=(d+1)*C-delta*N*N;rs.extend([R.real,R.imag])
    if der:
     ds=[(d+1)*dc[j+k*d]-4*delta*N*(z[j].real if k==0 else z[j].imag) for j,k in coords]
     rows.extend([[x.real for x in ds],[x.imag for x in ds]])
  return mp.matrix(rs),mp.matrix(rows) if der else None
 try:
  for step in range(6):
   r,J=evaluate(z);err=max(abs(x) for x in r)
   if err<mp.mpf('1e-105'):break
   dv=mp.lu_solve(J.T*J,-J.T*r)
   for q,(j,k) in enumerate(coords):z[j]+=dv[q]*(1 if k==0 else 1j)
  x=[int(mp.nint(v.real*D)) for v in z];y=[int(mp.nint(v.imag*D)) for v in z]
  R=variance_integer(x,y);assert R>=0
  # Check strictly positive unless exact. Exact threshold, not decimal comparison.
  assert R < __import__('fractions').Fraction(1,10**190),(d,float(R))
  out.append({'d':d,'gauge_pivot':piv,'integer_real':list(map(str,x)),'integer_imag':list(map(str,y)),'exact_variance_numerator':str(R.numerator),'exact_variance_denominator':str(R.denominator),'exact_variance_display':float(R),'certified_bound':'V < 1e-190','scope':'near-SIC only unless numerator exactly zero'})
  print(d,float(R),'PASS exact <1e-190',flush=True)
 except (ZeroDivisionError,ValueError,AssertionError) as e:
  print(d,'refinement not certified',str(e),flush=True)
(root/'certificates/r19_refined_candidates.json').write_text(json.dumps(out,indent=2)+'\n')
