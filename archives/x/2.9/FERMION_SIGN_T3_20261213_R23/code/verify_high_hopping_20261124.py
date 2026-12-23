#!/usr/bin/env python3
"""Independent numerical check beyond the old 6 r^2 < 1 requirement."""
import json
from pathlib import Path
import numpy as np
from scipy.special import expit
from verify_refined_dobrushin_20261124 import torus_matrix, certificate, log_odds, total_distance

beta=.65; Umax=.15; hop=.58
K,T,pts,_=torus_matrix(hop=hop,disorder=0)
N=K.shape[0]; U=np.full(N,Umax)
v=np.array([.04*np.cos(.41*i) for i in range(N)])
c=certificate(K,T,pts,U,beta)
assert 6*c['r_refined']**2>1 and c['alpha_refined_geometric']<1
s=np.random.default_rng(30001).integers(0,2,size=N)
maxrat=0.; numbad=0; observedmax=0.
for x in range(N):
    for y in range(N):
        if x==y: continue
        t=s.copy(); t[y]=0; lo=log_odds(K,U,v,t,beta,x)
        t[y]=1; hi=log_odds(K,U,v,t,beta,x)
        influence=abs(expit(hi)-expit(lo))
        d=total_distance(pts[x],pts[y],(3,3,3))
        upper=(beta*Umax)**2/(16*(1-c['r_refined'])**2)*c['r_refined']**(2*d)
        observedmax=max(observedmax,influence)
        maxrat=max(maxrat,influence/upper)
        if influence>upper+5e-12:numbad+=1
assert numbad==0
out={'date':'2026-11-24 KST','shape':[3,3,3], 'hop':hop,'beta':beta,'Umax':Umax,
     'certificate':c,'six_r_squared':6*c['r_refined']**2,
     'influence_pairs_tested':N*(N-1),'violations':numbad,
     'max_observed_influence':observedmax,'max_ratio_to_bound':maxrat}
f=Path(__file__).resolve().parent.parent/'results'/'high_hopping_20261124.json'
f.write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
