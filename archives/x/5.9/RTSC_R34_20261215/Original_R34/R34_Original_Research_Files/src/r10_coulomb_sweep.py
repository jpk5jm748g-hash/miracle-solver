#!/usr/bin/env python3
"""Coulomb-repulsion sensitivity of the *discretized* dynamically-screened kernel.
Neither chemical Coulomb values nor continuum T_c are inferred.
"""
from pathlib import Path
import sys,json
from scipy.optimize import brentq
sys.path.insert(0,str(Path(__file__).resolve().parent))
from r10_infinite_frequency import calc
B=Path(__file__).resolve().parent.parent;R=B/'results'
rows=[]
for N in (24,32):
 for mu in (0.,.025,.05,.08,.12):
  x=calc(N=N,M=6,nt=128,sector='even',mu_star=mu,include_bound=False)
  rows.append(x);print('N',N,'mu_star',mu,'eig',x['eigenvalue'],flush=True)
def fun(x):return calc(N=32,M=6,nt=128,sector='even',mu_star=x,include_bound=False)['eigenvalue']-1
root=brentq(fun,0.,.12,xtol=2e-5)
re={'rows':rows,'critical_mu_star_N32_M6':float(root),
    'scope':'finite N32 momentum and M6 Matsubara 300 K screened kernel, scalar rank-one Coulomb with fixed 800 meV frequency cutoff, normal Z determined from the phonon only'}
(R/'r10_coulomb_sweep.json').write_text(json.dumps(re,indent=2))
print('CRITICAL_MU_STAR',root)
