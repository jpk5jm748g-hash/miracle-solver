#!/usr/bin/env python3
"""R42 Euclidean-torus angular Galerkin kinetic + corrected finite-cube Dirichlet proton Green coefficients.
Computes optimal projective static pulse leakage for each electrostatic BVP grid.
"""
from pathlib import Path
import json,runpy,contextlib,io
import numpy as np
from scipy.constants import hbar,electron_mass as me, elementary_charge as e, epsilon_0,pi
from scipy.linalg import expm
ROOT=Path(__file__).resolve().parent
with contextlib.redirect_stdout(io.StringIO()):
    v42=runpy.run_path(str(ROOT/'verify_03.py'))
hmat=v42['hmat']
K0=hbar**2/(2*me*(1e-6)**2)
EC=e*e/(4*pi*epsilon_0*1e-6)
box=json.loads((ROOT/'box_poisson.json').read_text())
refs=v42['gates']
outputs=[]
for run in box['runs']:
  cou={int(k):complex(*a) for k,a in run['all_coeffs'].items()}
  nu=abs(cou[1]); t=pi*hbar/(2*nu*EC)
  for ncut in (2,3,5):
    ms,k,_=hmat(ncut)
    Dval=np.array([[cou.get(int(i-j),0) for j in ms] for i in ms],dtype=complex)
    H=K0*k+.5*EC*Dval
    U=expm(-1j*H*t/hbar)
    psi=U[:,np.where(ms==0)[0][0]]
    p1=float(abs(psi[ms==1][0])**2)
    pm=float(abs(psi[ms==-1][0])**2)
    pout=float(1-sum(abs(psi[np.isin(ms,[0,1])])**2))
    outputs.append({'box_grid':run['N'],'ncut':ncut,'t_nominal_s':t,'target':p1,'wrong':pm,'outside':pout,'unitarity_error':float(abs(sum(abs(psi)**2)-1))})
    print('box',run['N'],ncut,'time',t,'P+',p1,'P-',pm,'Pout',pout,flush=True)
assert all(r['unitarity_error']<1e-12 for r in outputs)
(ROOT/'box_gate.json').write_text(json.dumps({'source_model':'linear Poisson Dirichlet cube with two proton positions and R42 electron angular Galerkin kinetic; fixed radial transverse profile; perfect frozen proton/control assumptions','benchmarks':outputs,'R42_unbounded_Coulomb':refs},indent=2))
