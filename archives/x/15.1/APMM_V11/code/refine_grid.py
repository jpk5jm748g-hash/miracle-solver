#!/usr/bin/env python3
"""Re-run full-grid propagation at finer time steps for the selected pulse."""
from chirp import *
j=json.loads((D/'chirp_results.json').read_text());last=j['runs'][-1];_,model=pulse(last['N'],last['k'],last['F0_au'],last['pars'],rtol=2e-10,ret=True)
rows=[]
for dt in [.01,.005]:
 row=full_grid(model,dt);rows.append(row);print(row,flush=True)
(D/'grid_refinement.json').write_text(json.dumps(rows,indent=2))
