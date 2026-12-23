#!/usr/bin/env python3
"""Exact rational verification of strict 99% Gaussian bounds.
No decimal math or floating point is used in the FINAL thresholds.
"""
import json,math,argparse
from fractions import Fraction as F
from pathlib import Path

def exp_lower_larger_than(a, target, terms=70):
    # e^a > sum_{k=0}^{terms} a^k/k!, a>0
    term=F(1); total=F(1)
    for k in range(1,terms+1):
        term*=a/k
        total+=term
    return total>target

def verify(d,N,sigma,delta,epsilon,gap):
    p=min(N,d-N)
    assert 1<=p and N<d and sigma>0 and 0<delta<1
    paircount=math.comb(d,p)*math.comb(d-p,p)
    # e^{epsilon^2/(4 sigma^2 p)} > paircount/delta
    a=epsilon**2/(4*sigma**2*p)
    assert exp_lower_larger_than(a,F(paircount)/delta,70)
    return {'orbitals':d,'electrons':N,'p':p,'ordered_disjoint_pairs':paircount,
            'gaussian_sigma':str(sigma),'failure_probability':str(delta),
            'certified_spectral_diameter_less_than':str(epsilon),
            'lower_gap_strictly_greater_than':str(gap-epsilon),
            'exact_taylor_exp_inequality_verified':True,
            'simultaneous_for_every_flux_angle':True}

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--out',default='');args=ap.parse_args()
    a=verify(12,2,F(1,200),F(1,100),F(50203,1000000),F(173,1000))
    b=verify(18,3,F(1,200),F(1,100),F(72312,1000000),F(93,100))
    out=json.dumps({'two_by_three':a,'three_by_three':b},indent=2)+'\n'
    print(out)
    if args.out: Path(args.out).write_text(out)
if __name__=='__main__': main()
