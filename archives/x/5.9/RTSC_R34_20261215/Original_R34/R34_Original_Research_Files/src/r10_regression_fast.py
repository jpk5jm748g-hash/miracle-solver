#!/usr/bin/env python3
"""Independent quick numerical checks against frozen R10 outputs; does not recompute every scan."""
import json,sys,math
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from r10_infinite_frequency import calc
from r10_meissner_bcs import run
B=Path(__file__).resolve().parent.parent; R=B/'results'
old=json.loads((R/'r10_frequency_convergence.json').read_text())
old2=json.loads((R/'r10_coulomb_sweep.json').read_text())['rows']
tests=[(24,16,'odd-even',0),(24,64,'odd-even',0),(32,6,'even',0),(32,6,'even',.12)]
for n,m,sect,mu in tests:
 z=calc(n,m,sector=sect,mu_star=mu,nt=max(128,2*m+36),include_bound=False)
 pool=old if sect=='odd-even' else old2
 target=next((r['eigenvalue'] for r in pool if r['N']==n and r['M']==m and r.get('mu_star',0)==mu and r.get('sector','odd-even')==sect),None)
 assert target is not None,(n,m,sect,mu)
 err=abs(z['eigenvalue']-target)
 assert err<3e-7,(n,m,sect,mu,err)
 print('PASS',n,m,sect,mu,'eig',z['eigenvalue'],'error',err,flush=True)
check=run(64)
ref=next(r for r in json.loads((R/'r10_meissner_bcs.json').read_text()) if r['grid_N']==64)
assert abs(check['onsite_attractive_Hubbard_U_eV']-ref['onsite_attractive_Hubbard_U_eV'])<1e-10
assert abs(check['stiffness_coefficients_eV'][0]-ref['stiffness_coefficients_eV'][0])<1e-8
print('BCS_CONTROL_PASS',check['gap_eV'],check['onsite_attractive_Hubbard_U_eV'])
