#!/usr/bin/env python3
"""Exact canonical thermal finite-size flux curvature for the R16 thin torus.
Full electron-phonon Hamiltonian diagonalized at +/-flux steps. Twist != Meissner.
"""
import sys,json,time,math
from pathlib import Path
import numpy as np
from scipy.linalg import eigvalsh
from scipy.special import logsumexp
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT/'src'))
from r16_finite_density import ham,KT

def thermodynamic_free_energy(n,nph,g,flux):
 H,B=ham(n=n,nph=nph,g=g,flux=flux)
 Es=eigvalsh(H,check_finite=False,driver='evr')
 return -KT*logsumexp(-Es/KT)

def evaluate(n,nph,g=.055,steps=(.01,.005,.0025)):
 F0=thermodynamic_free_energy(n,nph,g,0.)
 rows=[]
 for step in steps:
  Fp=thermodynamic_free_energy(n,nph,g,step)
  Fm=thermodynamic_free_energy(n,nph,g,-step)
  F2=(Fp+Fm-2*F0)/step**2
  theta=F2/(2*math.pi)**2
  # Lx=2; V=4 thin torus, so Lx^2/V=1.
  D=theta
  bound=2*.042*(2*n)/4
  rows.append(dict(n_pairs=n,nph=nph,flux_step=step,
      F0_eV=float(F0),flux_phi_second_derivative_eV=float(F2),
      normalized_twist_stiffness_eV_per_cell=float(D),
      fsum_upper_bound_eV_per_cell=float(bound),bound_pass=bool(D<=bound+1e-7)))
 return rows

if __name__=='__main__':
 rows=[]
 for n,nph in ((1,3),(2,3)):
  start=time.perf_counter();out=evaluate(n,nph)
  rows.extend(out)
  print('pairs',n,'seconds',round(time.perf_counter()-start,1),'d_last',out[-1]['normalized_twist_stiffness_eV_per_cell'],'upper',out[-1]['fsum_upper_bound_eV_per_cell'],flush=True)
 (ROOT/'results/r16_finite_density_flux.json').write_text(json.dumps(rows,indent=2))
