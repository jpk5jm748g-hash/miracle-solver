#!/usr/bin/env python3
"""Topology and parallel verification checks for explicit finite models."""
from pathlib import Path
import json,csv,itertools
import numpy as np
ROOT=Path(__file__).resolve().parents[1];D=ROOT/'data'; R=json.loads((D/'results.json').read_text())
ring=[]
for n in [8,12,24]:
    for phi in [0,np.pi]:
        H=np.zeros((n,n),complex)
        for j in range(n):
            k=(j+1)%n; H[k,j]=-np.exp(1j*phi/n);H[j,k]=H[k,j].conjugate()
        exact=np.sort(-2*np.cos((2*np.pi*np.arange(n)+phi)/n)); diff=max(abs(np.linalg.eigvalsh(H)-exact)); assert diff<1e-12
        ring.append({'sites':n,'phase_rad':float(phi),'spectral_error_in_J':float(diff),'ground_in_J':float(exact[0])})
# Bipartite site scheduling on an even periodic cubic lattice: nearest neighbors only.
for L in [4,8,16]:
    for x in itertools.product(range(L),repeat=3):
        for axis in range(3):
            y=list(x);y[axis]=(y[axis]+1)%L;assert sum(x)%2!=sum(y)%2
p=R['manufacturing']['continuous_lower'];s=R['verification']['sensitivity'];f=R['verification']['false_positive']; tau=R['manufacturing']['T_ns']
rows=[]
# m independent nondestructive readouts per attempt, all must accept.
# This is an explicit synthetic readout/reset model, not a measured detector.
for m in [1,2,3,4]:
    g=p*s**m;b=(1-p)*f**m;a=g+b
    for K in [1,2,3,4,5,6,8]:
        good=g/a*(1-(1-a)**K); bad=b/a*(1-(1-a)**K); rej=(1-a)**K
        attempts=(1-(1-a)**K)/a
        rows.append(dict(readouts=m,attempts_max=K,good=good,bad=bad,reject=rej,expected_attempts=attempts,union_1000=max(0,1-1000*(bad+rej)),union_1000000=max(0,1-1e6*(bad+rej)),normalized_cost=attempts*(1+.1*m),max_control_time_ns=K*tau))
# Example: minimize declared normalized per-cycle cost on feasible finite grid.
feas=[v for v in rows if v['union_1000']>=.999]; best=min(feas,key=lambda v:v['normalized_cost'])
with (D/'parallel.csv').open('w',newline='') as h:
    w=csv.DictWriter(h,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
(D/'scaling.json').write_text(json.dumps({'ring':ring,'verified_even_lattices':[4,8,16],'best_for_1000_at_0.999':best},indent=2)+'\n');print(best)
