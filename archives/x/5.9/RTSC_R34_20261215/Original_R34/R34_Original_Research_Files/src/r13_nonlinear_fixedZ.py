#!/usr/bin/env python3
"""Finite-grid, fixed-normal-Z, fully nonlinear gap equation with one screened
phonon kernel from R09 and with/without rank-one Coulomb. Theorem provides an
exact eigenvalue iff criterion on ANY finite selfadjoint discretization;
these iterative finite-grid numbers are not a selfconsistent G-D-vertex solution.
"""
from pathlib import Path
import sys,json,time
import numpy as np
from scipy.fft import fftn,ifftn,fft,ifft
from r13_yukawa_eigen import prepare, KT
ROOT=Path(__file__).resolve().parent.parent

def solve(N=16,M=6,steps=1200,delta_eV=.04):
 t0=time.perf_counter(); dat=prepare(N,M,128)
 shape=dat['shape'];Q=dat['Q'];g=dat['g']; Z=dat['Z']; KF2=dat['KF2']; a=np.array([(2*n+1)*Z[n] for n in range(M)])
 d=g*a; a0=float(np.pi*KT); ind=np.arange(4*N)
 def proj(arr):return .5*(arr+arr[:,(-ind)%(4*N)])
 def B(z):
  x=g*proj(z)
  v=fftn(x,axes=(-3,-2,-1));ext=np.zeros((4*M,*shape),complex)
  ext[:M]=v[::-1];ext[M:2*M]=v
  y=ifft(fft(ext,axis=0,workers=2)*KF2,axis=0,workers=2)[M:2*M]
  return proj(g*ifftn(y,axes=(-3,-2,-1)).real/Q)
 z=np.zeros((M,*shape))
 # initial gap 40 meV on the first 2 frequencies, converted into z
 init_phi=delta_eV/a0
 z[:2]=d[:2]*init_phi/np.sqrt(a[:2]**2+init_phi**2)
 z=proj(z)
 rec=[]
 for j in range(steps):
  y=B(z)
  znew=np.zeros_like(z)
  ok=d>1e-110
  znew[ok]=y[ok]/np.sqrt(1+(y[ok]/d[ok])**2)
  change=float(np.max(np.abs(znew-z)))
  z=proj(znew)
  if j in [0,1,2,3,7,15,31,63,127,255,511,799,1199] or j==steps-1:
   u=np.divide(z,d,out=np.zeros_like(z),where=ok)
   phi=np.divide(a*u,np.sqrt(np.maximum(1-u*u,1e-300)),out=np.zeros_like(u),where=ok)
   gap=a0*phi
   diff=change
   rec.append({'iteration':j+1,'max_gap_meV':float(np.max(np.abs(gap))*1e3),'weighted_sum_gap_meV':float((np.mean(gap[0]))*1e3),'iterate_sup_change':diff})
  if j>30 and change < 1e-13 and np.max(abs(z))>1e-12:break
 # Compute the gap map residual in variables phi:
 b=B(z)
 u=np.divide(z,d,out=np.zeros_like(z),where=ok)
 lhs=z/np.sqrt(np.maximum(1-u*u,1e-300))
 res=float(np.linalg.norm(b-lhs)/(np.linalg.norm(lhs)+1e-100))
 phi=np.divide(a*u,np.sqrt(np.maximum(1-u*u,1e-300)),out=np.zeros_like(u),where=ok)
 row={'N':N,'M':M,'kBT_eV':KT,'iterations':j+1,'max_gap_meV':float(np.max(np.abs(phi))*a0*1e3),
      'gap_first_Matsubara_meV':float(np.max(np.abs(phi[0]))*a0*1e3),
      'nonlinear_relative_residual':res,'time_s':time.perf_counter()-t0,'trace':rec,'scope':'finite 6-frequency, normal G and Z and D fixed; no Coulomb; discrete 300K model, not experimental material'}
 return row
if __name__=='__main__':
 rows=[solve(16,6,steps=800)]
 for r in rows:print({k:v for k,v in r.items() if k!='trace'},flush=True)
 (ROOT/'results/r13_nonlinear_fixedZ.json').write_text(json.dumps(rows,indent=2))
