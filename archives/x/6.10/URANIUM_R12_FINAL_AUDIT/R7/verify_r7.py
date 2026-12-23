#!/usr/bin/env python3
"""Finite exact checks of a general spectral-geometric inequality, no material data."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import json
count=0
for n in product(range(-4,5),repeat=3):
    k=tuple(Q(x) for x in n)
    for a in [(Q(1,2),Q(0),Q(0)),(Q(1,3),Q(-1,4),Q(1,5)),(Q(0),)*3]:
        a2=sum(x*x for x in a)
        for mu in [Q(0),Q(2),Q(7,3)]:
            e0=sum(x*x for x in k)+mu
            e1=sum((x+y)**2 for x,y in zip(k,a))+mu
            for eps in [Q(1,4),Q(1,2),Q(3,4)]:
                assert (1-eps)*e0-(1/eps-1)*a2<=e1<=(1+eps)*e0+(1+1/eps)*a2
                count+=1
# Exact ground multiplicity for angular modes; general result follows from analytic proof.
mode=list(product(range(-2,3),repeat=3))
periodic=[sum(Q(x)**2 for x in n) for n in mode]
twisted=[(Q(n[0])+Q(1,2))**2+Q(n[1])**2+Q(n[2])**2 for n in mode]
assert min(periodic)==0 and periodic.count(min(periodic))==1
assert min(twisted)==Q(1,4) and twisted.count(min(twisted))==2
result={'scope':'Abstract scalar operators; no material simulation', 'rational_inequalities_checked':count,'periodic_ground_multiplicity':1,'sign_ground_multiplicity':2,'all_assertions':'PASS','weyl_asymptotic':'Analytical deduction; not numerically simulated'}
Path(__file__).with_name('verification_r7.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
