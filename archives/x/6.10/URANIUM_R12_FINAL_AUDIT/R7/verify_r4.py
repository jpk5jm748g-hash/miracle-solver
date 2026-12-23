#!/usr/bin/env python3
"""Exact arithmetic for abstract spectra and finite groups only."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import json
from verify_r1 import exp_minus_interval, outward_decimal

# Rational phase matrix diag(1/3,1/4) with a zero third column.
# Its finite subgroup is Z_3 x Z_4; use integer residue characters.
group = list(product(range(3),range(4)))
assert len(group)==12
# A character is trivial iff its residues vanish for every group element.
# This verifies the annihilator, not floating-point complex exponentials.
count=0
for n,m in product(range(-8,9),repeat=2):
    trivial = all((4*n*r+3*m*s)%12==0 for r,s in group)
    assert trivial == (n%3==0 and m%4==0)
    count+=1

def energy(n,a):
    return sum((Q(i)+j)**2 for i,j in zip(n,a))

def gap(a):
    return sum(min(x%1,1-x%1)**2 for x in a)

a_list=[(Q(0),Q(0),Q(0)),(Q(1,2),Q(0),Q(0)),(Q(1,4),Q(1,6),Q(0))]
for a in a_list:
    assert min(energy(n,a) for n in product(range(-3,4),repeat=3))==gap(a)
assert [gap(a) for a in a_list]==[Q(0),Q(1,4),Q(13,144)]
# Synthetic transverse spectrum: not a physical disk spectrum.
# M=1, J=1, unit circles; angular complement begins at 1/4+4.
mu=[Q(0),Q(1),Q(7,4),Q(4)]
M=1; J=1; a=a_list[1]
angles=list(product(range(-4,5),repeat=3))
def kept(n):
    return abs(Q(n[0])+Q(1,2))<=Q(M)+Q(1,2) and abs(n[1])<=M and abs(n[2])<=M
excluded=min(energy(n,a)+v for n in angles for j,v in enumerate(mu) if not (kept(n) and j<=J))
rank=sum(kept(n) for n in angles)*(J+1)
assert excluded==min(Q(17,4),gap(a)+mu[J+1])==2
assert rank==(2*M+2)*(2*M+1)**2*(J+1)==72
lohi=exp_minus_interval(excluded)
assert lohi[1]-lohi[0]<Q(1,10**30)
b=Q(1,2)
sep2=2*b*b
assert sep2==Q(1,2) and sep2/4==Q(1,8)
result={"scope":"Abstract finite-group and additive-spectrum arithmetic, no material data",
        "group_order":len(group),"character_pairs_checked":count,
        "character_gaps":[str(gap(a)) for a in a_list],
        "synthetic_angular_modes":len(angles),"synthetic_transverse_values":[str(x) for x in mu],
        "synthetic_minimum_excluded":str(excluded),"synthetic_rank":rank,
        "synthetic_heat_tail_interval_t1":outward_decimal(lohi),
        "internal_interval_width_lt":"1e-30","two_density_squared_distance":str(sep2),
        "two_state_squared_minimax_bound":str(sep2/4),"all_assertions":"PASS"}
Path(__file__).with_name('verification_r4.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
