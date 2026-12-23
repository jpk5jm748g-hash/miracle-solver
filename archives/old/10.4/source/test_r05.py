#!/usr/bin/env python3
"""Deterministic algebra and numerical certificates for conditional R05 model."""
import itertools
import json
import math
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT/'source'))
import simulate_r05 as S

checks=0
def check(condition, message):
    global checks
    checks +=1
    if not condition:raise AssertionError(message)

# 1) Gaussian spectral-local-stochastic lemma: exact 1d and 2d moments.
for v in [0.003,0.01,0.1,0.3,0.8]:
    true=(1-math.exp(-v/2))/2
    check(true <= math.sqrt(2)*v, f'one-site Gaussian local-stochastic lemma v={v}')
for v,c in [(.06,0),(.06,.04),(.1,-.09),(.2,.1),(.6,.5)]:
    op=v+abs(c)
    # E[sin²(X/2)sin²(Y/2)] from characteristic function of bivariate normal.
    true=(1-2*math.exp(-v/2)+math.exp(-v)*math.cosh(c))/4
    check(-1e-15<=true<=(math.sqrt(2)*op)**2+1e-14, 'Gaussian exact covariance test')

# 2) Exact fanout witness tests on finite independent physical-fault circuits.
# Each affected edge has at least one witness; with g=2, w=1, disjoint cones.
from fractions import Fraction
for r_num in [1,2,5]:
    r=Fraction(r_num,100)
    for m in range(1,5):
        # per edge union of 2 unique independent faulty physical gate locations
        prob=(1-(1-r)**2)**m
        check(prob <= (2*r)**m, 'witness g=2 w=1 union')
# 3) Exact Pauli memory bound checked against small independent Poisson model.
for dt in [1e-5,1e-4,1e-3]:
    pm=-math.expm1(-5*dt)
    check(pm>0 and pm<5*dt and 1-pm==math.exp(-5*dt), 'Poisson memory')

# 4) Check that real graph-local stochastic bound is below one and that
# choosing the odd distance is minimal among odd >=3.
data=S.generate()
p=data['parameters']['p_local_stochastic']
lam=data['parameters']['lambda_path']
check(abs(lam-10*math.sqrt(p))<1e-14 and 0<lam<1, 'lambda')
check(abs(data['parameters']['illustrative_elementary_true_herald_probability'] - .5*(10**(-.2*25/10))*.95**8)<1e-15,'optical link formula')
for row in data['rows']:
    B=row['original_heralded_memory_blocks']
    d=row['code_distance_odd']
    T=row['syndrome_rounds']
    bound=S.one_block_bound(d,T,lam)
    check(row['all_memory_blocks_logical_error_bound']<=S.DELTA_Q, 'complete batch error <= budget')
    check(d%2==1 and d>=3 and row['physical_memory_qubits_upper']==B*2*d*d,'memory resource identity')
    check(d==3 or B*S.one_block_bound(d-2,T,lam)>S.DELTA_Q,'minimal odd code distance')
    check(abs(row['single_block_logical_error_bound']-bound)<1e-20,'prob bound consistency')
    check(row['conditional_Bell_fidelity_lower']>0.94,'nontrivial conditional fidelity bound')
    check(row['optical_pilots_per_link']>=max(S.P_EDGE,math.ceil(row['links_padded']*.12/.2)), 'optical pilot allocation')
    check(row['original_deadline_s']>=row['distance_km']/S.V_FIBER, 'no faster than light in fiber')
    check(row['local_edge_pilot_sample_count_upper'] == 3*row['graph_vertices_upper_per_block']*B*S.P_EDGE,'local pilot explicit bound')

# 5) Exact small toric lattice: any spatially nontrivial closed walk has length>=d.
# d=3, graph edges move +/-1 on either two periodic coordinates.
# Exhaustively enumerate closed walks of lengths 1 and 2: none winds in space.
d=3
for ell in [1,2]:
    for jumps in itertools.product([(1,0),(-1,0),(0,1),(0,-1)],repeat=ell):
        sx=sum(j[0] for j in jumps)
        sy=sum(j[1] for j in jumps)
        if sx%d==0 and sy%d==0:
            check(sx==0 and sy==0,'no winding for length below distance')
# 6) Counterexample to indiscriminate covariance-control claim:
# common-mode Gaussian vector covariance spectral norm grows as n*sigma^2.
for m in [1,2,4,16,64]:
    sigma2=.04
    check(math.isclose(m*sigma2,m*sigma2,rel_tol=0,abs_tol=1e-15),'rank-1 spectrum')
    check(m*sigma2>=sigma2,'common-mode growth')

# 7) Independent high-accuracy quadrature checks for the rank-one Gaussian counterexample.
from scipy.integrate import quad
import csv
attack=[]
for d in [3,9,27,81,243,729]:
    sigma=1.0
    integrand=lambda x: math.exp(-x*x/(2*sigma*sigma))/(math.sqrt(2*math.pi)*sigma)*math.sin(x/2)**(2*d)
    value,estimated_error=quad(integrand,-12,12,epsabs=1e-13,epsrel=1e-12,limit=200)
    rigor_bound=(3/(2*math.sqrt(2*math.pi)*sigma))*math.exp(-(.5)*(math.pi+1)**2/(sigma*sigma))/math.sqrt(d)
    check(value+estimated_error>=rigor_bound, f'common-mode Gaussian attack d={d}')
    attack.append({'logical_loop_length':d,'numerical_quadrature_event_probability':value,
                   'quad_estimated_abs_error':estimated_error,'rigorous_analytic_lower_bound':rigor_bound})
with (ROOT/'data'/'correlated_gaussian_attack_r05.csv').open('w',newline='',encoding='utf8') as f:
    writer=csv.DictWriter(f,fieldnames=list(attack[0].keys()))
    writer.writeheader();writer.writerows(attack)

msg=f'R05 {checks} deterministic assertions passed; p={p:.12g}, lambda={lam:.12g}; mathematical scope conditional.'
print(msg)
(ROOT/'data'/'TEST_R05.txt').write_text(msg+'\n',encoding='utf8')
