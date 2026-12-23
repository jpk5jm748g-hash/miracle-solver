#!/usr/bin/env python3
"""Exact rational synthetic tests; no material inputs or external solvers."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import json
from verify_r1 import exp_minus_interval, outward_decimal
from verify_r2 import mm

def main():
    # A rational phase grid illustrates the distinction from continuous Haar measure.
    counts = Counter((i % 5, j % 7) for i,j in product(range(35), repeat=2))
    assert len(counts)==35 and set(counts.values())=={35}
    # Synthetic positive two-dimensional H; [J,V]^T[J,V] = 4/9 I.
    J=[[1,0],[0,-1]]
    V=[[0,Q(1,3)],[Q(1,3),0]]
    H=[[1,Q(1,3)],[Q(1,3),2]]
    assert H[0][0]>0 and H[0][0]*H[1][1]-H[0][1]**2>0
    JV,VJ=mm(J,V),mm(V,J)
    C=[[a-b for a,b in zip(r,s)] for r,s in zip(JV,VJ)]
    assert mm(list(map(list,zip(*C))),C)==[[Q(4,9),0],[0,Q(4,9)]]
    # Joint cutoff: exact synthetic angular frequencies with constant disk mode.
    M=3
    R=(1,2,3)
    def E(n):
        return ((Q(n[0])+Q(1,2))/R[0])**2+sum((Q(n[i],R[i]))**2 for i in (1,2))
    def kept(n):
        return abs(Q(n[0])+Q(1,2))<=Q(M)+Q(1,2) and abs(n[1])<=M and abs(n[2])<=M
    modes=list(product(range(-9,10),repeat=3))
    assert all(E(n)==E((-n[0]-1,-n[1],-n[2])) and kept(n)==kept((-n[0]-1,-n[1],-n[2])) for n in modes)
    gap=min(E(n) for n in modes)
    excluded=min(E(n) for n in modes if not kept(n))
    analytical=min((Q(M)+Q(3,2))**2/R[0]**2,gap+Q((M+1)**2,R[1]**2),gap+Q((M+1)**2,R[2]**2))
    assert gap==Q(1,4) and excluded==analytical==Q(73,36)
    tail=exp_minus_interval(excluded/2)
    assert tail[1]-tail[0]<Q(1,10**30)
    # d=5, relative metric eigenvalues in [1,4]. Exact factors.
    low=Q(1,2**7); high=Q(2**5)
    assert low**2==Q(1,4**7) and high**2==4**5
    # Same geometric data, distinct lowest-energy bound.
    a=eps=Q(1)
    quotient=(eps**2/2-a*eps)/(1+eps**2/2)
    assert quotient==Q(-1,3)
    output={'scope':'Generic mathematical benchmarks only; no uranium simulation',
      'arithmetic':'exact integer and rational', 'phase_grid_states':len(counts),
      'phase_grid_multiplicity':35, 'commutator_squared_norm':'4/9',
      'angular_modes_checked':len(modes), 'angular_ground':'1/4',
      'minimum_excluded':'73/36', 'heat_time':'1/2',
      'heat_tail_interval':outward_decimal(tail), 'rational_interval_width_lt':'1e-30',
      'metric_gap_factors':[str(low),str(high)], 'variational_quotient':str(quotient),
      'all_assertions':'PASS'}
    Path(__file__).with_name('verification_r3.json').write_text(json.dumps(output,indent=2)+'\n')
    print(json.dumps(output,indent=2))
if __name__=='__main__': main()
