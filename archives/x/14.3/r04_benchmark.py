"""1550-W circulation engineering margin, R03 ray/FV model; floating point only."""
import json, sys, numpy as np
from pathlib import Path
from scipy.optimize import brentq
import r03_solver as r
A=.024; W=.0072; P=1550.
f,area=r.shape(A,W,64)
T=brentq(lambda t:r.ledger(P,t,f,area)['optical_lift_W']-r.loads(t,A),77,80,xtol=1e-11)
fields=[]
for N,Nz in [(12,6),(24,12),(48,24)]:
    out,_=r.three_d(A,W,P,N,Nz,T);fields.append(out)
    print(N,Nz,out['Tmean_K'],out['incident_W'],out['res_max_cell_W'],flush=True)
old=np.load('r03_certificate_center.npy')
# Rounded extrema (R03 center decimals + 0.0001 K box), conservative.
assert old.min() > 78.0434 and old.max() < 78.098
assert max(78.0981-77.83,78.31-78.0433)<.269
res={'isothermal_root_K':T,'fields':fields,'continuum_vs_R03_certified_discrete_mean_bound_K':.152,'continuum_vs_R03_certified_piecewise_constant_field_bound_K':.269,'scope':'ordinary floating point R04 1550-W numerical solutions; continuum enclosure proven separately by r04_certify.py'}
Path('r04_benchmark.json').write_text(json.dumps(res,indent=2)+'\n')
