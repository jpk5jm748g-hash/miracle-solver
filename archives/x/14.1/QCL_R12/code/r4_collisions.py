"""Exact rational conservation test for a 2D momentum/energy resonant two-particle collision set.
Weights are unit illustrative rates, not computed Coulomb matrix elements."""
from fractions import Fraction as F
from itertools import product,combinations
from collections import defaultdict
import json
from pathlib import Path
D=Path(__file__).resolve().parents[1]/'data'
if __name__=='__main__':
    k=list(product(range(-2,3),repeat=2));E=[a*a+b*b for a,b in k];groups=defaultdict(list)
    for i,j in combinations(range(len(k)),2):groups[(k[i][0]+k[j][0],k[i][1]+k[j][1],E[i]+E[j])].append((i,j))
    f=[F((3*i+7)%23+1,25) for i in range(len(k))];d=[F(0)]*len(k);n=0;positive_entropy_sign=True
    for g in groups.values():
        for (i,j),(a,b) in combinations(g,2):
            if len({i,j,a,b})<4:continue
            x=f[i]*f[j]*(1-f[a])*(1-f[b]);y=f[a]*f[b]*(1-f[i])*(1-f[j]);v=x-y;d[i]-=v;d[j]-=v;d[a]+=v;d[b]+=v;n+=1;positive_entropy_sign &= (v>=0)==(x>=y)
    res=[sum(d),sum(a[0]*b for a,b in zip(k,d)),sum(a[1]*b for a,b in zip(k,d)),sum(a*b for a,b in zip(E,d))];assert all(x==0 for x in res) and positive_entropy_sign
    r=dict(momentum_states=len(k),resonant_pair_collisions=n,particle_momentum_energy_residuals=list(map(str,res)),entropy_sign_test=positive_entropy_sign,scope='unit rate exact arithmetic collision identity, no device Coulomb rates');(D/'r4_collisions.json').write_text(json.dumps(r,indent=2));print(r)
