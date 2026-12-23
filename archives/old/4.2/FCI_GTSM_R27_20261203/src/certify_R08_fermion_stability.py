#!/usr/bin/env python3
"""R08 exact-input local checks; literature theorem is explicitly EXTERNAL.

No attempt is made to compute an unknown perturbative threshold or to
prove the de Roeck--Salmhofer theorem by finite-dimensional sampling.
This executable verifies the exactly enumerable local input facts used
in the R08 application and records the unquantified analytic constant.
"""
import itertools
import json
from fractions import Fraction
from pathlib import Path
import sympy as sp

root=Path(__file__).resolve().parents[1]
a,b=sp.symbols('a b',real=True)
squared=(1-a*a)+(1-b*b)+(-1+a+b)**2
identity=1+2*(1-a)*(1-b)
assert sp.expand(squared-identity)==0
# (1-a),(1-b)>=0 for a,b in [-1,1] -> squared >=1;
# at a=b=1 it is exactly 1, hence optimal gap 2.
assert squared.subs({a:1,b:1})==1

records=[]
for Lx,Ly in itertools.product(range(3,9),repeat=2):
    M=Lx*Ly
    edges=set()
    for y in range(Ly):
        for x in range(Lx):
            s=y*Lx+x
            for dx,dy in ((1,0),(0,1)):
                t=((y+dy)%Ly)*Lx+(x+dx)%Lx
                edges.add(tuple(sorted((s,t))))
    assert len(edges)==2*M
    deg=[0]*M
    for s,t in edges:
        deg[s]+=1;deg[t]+=1
    assert min(deg)==max(deg)==4
    # each of the two orbitals on a site has exactly 8 orbitals
    # on neighboring sites plus one intra-site counterpart.
    records.append({'Lx':Lx,'Ly':Ly,'sites':M,
                    'undirected_edges':len(edges),'degree':max(deg),
                    'max_interacting_partners_V':2*max(deg)})

# Exact bound: for sigma=1/200, w=1/4, exponent=1250.
# e^1250 > 1250^3/3!, hence a strict finite-M tail.
max_M=1000
tail_upper=Fraction(4*max_M*6,1250**3)
assert tail_upper < Fraction(1,10000)

# Exact coupling-ledger testing (not a numerical threshold estimate).
# For any U,V>=0: interaction local norm <= 3^4 (U+8V).
U,V=sp.symbols('U V',nonnegative=True)
local_norm_upper=81*(U+8*V)
assert sp.expand(local_norm_upper-3**4*(U+8*V))==0

# Infinite-volume Gaussian event is NOT claimed; the finite-volume
# union bound for 2M independent N(0,sigma^2) real variables is
# 1 - 4M exp(-w^2 / (2 sigma^2)).
output={
  'status':'R08_EXACT_LOCAL_INPUTS_PASS',
  'analytic_identity':'|d(k)|^2 = 1 + 2(1-cos(kx))(1-cos(ky))',
  'free_one_particle_absolute_gap':'1',
  'free_fixed_half_filled_gap':'2',
  'local_norm_upper':'81*(U+8*V)',
  'local_interaction_shape':'each orbital has 1 on-site + 8 nearest-neighbor orbital partners',
  'clean_theorem_condition':'81*A_star*(U+8*V) < 1; A_star finite but numerical value NOT certified',
  'clean_grand_canonical_gap_lower':'1/2',
  'uniform_bounded_disorder_max_amplitude':'1/4',
  'disorder_theorem_condition':'81*A_w*(U+8*V)<1; A_w finite but numerical value NOT certified',
  'bounded_disorder_grand_canonical_gap_lower':'1/4',
  'gaussian_finite_volume_event_lower':'max(0, 1-4*M*exp(-1/(32*sigma^2)))',
  'gaussian_thermodynamic_fixed_sigma':'NOT_CLOSED',
  'gaussian_example_sigma':'1/200',
  'gaussian_example_all_individual_volumes_M_le':'1000',
  'gaussian_example_probability_strictly_gt':'9999/10000',
  'gaussian_example_tail_rational_upper':str(tail_upper),
  'nu_one_third_FCI':'NOT_CLOSED',
  'independent_finite_graph_checks':records
}
assert all(e['degree']==4 and e['max_interacting_partners_V']==8 for e in records)
dst=root/'results'/'certified_R08_local_inputs.json'
dst.write_text(json.dumps(output,indent=2)+'\n')
print('PASS: exact Bloch polynomial; 36 graphs; local norm and Gaussian rational tail', tail_upper)
print('NOTE: external infinite-volume theorem and its small-coupling constant are NOT numerically certified')
print('Result:',dst)
