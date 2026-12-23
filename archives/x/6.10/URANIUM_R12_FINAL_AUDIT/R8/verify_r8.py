#!/usr/bin/env python3
"""Exact algebra regression for generic characters and deck sectors; no material data."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import json, platform

def cmul(z,w):
    return (z[0]*w[0]-z[1]*w[1],z[0]*w[1]+z[1]*w[0])
def norm2(z):
    return z[0]**2+z[1]**2

a=0
for r,i in product(range(-8,9),repeat=2):
    z=(Q(r,7),Q(i,11))
    for w in [(1,0),(-1,0),(0,1),(0,-1)]:
        assert norm2(cmul(z,w))==norm2(z)
        a+=1
b=0
for p,q,r,s in product(range(-4,5),repeat=4):
    even=(Q(p,3),Q(q,5)); odd=(Q(r,7),Q(s,11))
    # Two sheets, with Haar probability on each point.
    rho=even+even
    g=odd+tuple(-v for v in odd)
    assert sum(x*y for x,y in zip(rho,g))==0
    assert sum((x-y)**2 for x,y in zip(rho,g))==sum(x*x for x in rho)+sum(y*y for y in g)
    b+=1
result={'scope':'Generic character and deck-sector algebra; no material-specific simulation', 'python_version':platform.python_version(),'character_norm_checks':a,'orthogonal_distance_checks':b,'all_assertions':'PASS','continuum_proofs':'analytic, not solver verified'}
Path(__file__).with_name('verification_r8.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
