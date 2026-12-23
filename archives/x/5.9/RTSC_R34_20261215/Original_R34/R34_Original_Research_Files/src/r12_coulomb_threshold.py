#!/usr/bin/env python3
"""R12: rank-one pseudopotential threshold of R11 screened kernel.
Uses the SAME R09/R11 phonon and Z_n and changes only prescribed mu_star.
This is an independent numerical parameter sensitivity, not physical Coulomb prediction.
"""
import sys, json, time, os
from pathlib import Path
sys.path.insert(0,str(Path(__file__).parent))
from r10_infinite_frequency import calc
root=Path(__file__).resolve().parent.parent
r=[]
for N,mus in [(32,[0.0,.04,.05,.06,.12]),(48,[0.0,.02,.03,.04,.12])]:
 for mu in mus:
  start=time.time();a=calc(N,6,nt=128,include_bound=False,sector='even',mu_star=mu,tol=5e-7)
  row={'N':N,'M':6,'mu_star':mu,'lambda_max':a['eigenvalue'],'ritz_residual':a['ritz_residual'],'seconds':time.time()-start}
  r.append(row);print(json.dumps(row),flush=True)
  (root/'results/r12_coulomb_threshold.json').write_text(json.dumps(r,indent=2))
