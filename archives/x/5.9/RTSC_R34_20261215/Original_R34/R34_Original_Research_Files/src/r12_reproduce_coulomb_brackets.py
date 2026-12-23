#!/usr/bin/env python3
"""Re-run only the four R12 numerical Coulomb crossing checks, without 64^3 extension."""
import json,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).parent))
from r10_infinite_frequency import calc
R=Path(__file__).resolve().parent.parent/'results'
rows=[]
for n,mus in [(32,[.0479,.0480]),(48,[.0247,.0248])]:
 for mu in mus:
  v=calc(n,6,nt=128,include_bound=False,sector='even',mu_star=mu,tol=1e-8)
  row={'N':n,'mu_star':mu,'eigenvalue':v['eigenvalue'],'ritz_residual':v['ritz_residual']}
  print(row,flush=True);rows.append(row)
(R/'r12_coulomb_brackets_reproduced.json').write_text(json.dumps(rows,indent=2))
