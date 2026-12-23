#!/usr/bin/env python3
"""Exact rational checks for dimensionless geometric models only.
No uranium-specific nuclear dynamics, material parameters, or experiments.
Python 3.9+ standard library; no third-party dependencies.
"""
from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path

def exp_minus_interval(x, n=100):
    """Enclose exp(-x) using the positive Taylor sum for exp(x)."""
    x = Q(x)
    assert x >= 0 and x < n+2
    term = total = Q(1)
    for j in range(1,n+1):
        term *= x/j
        total += term
    next_term = term*x/(n+1)
    remainder_bound = next_term/(1-x/Q(n+2))
    return 1/(total+remainder_bound), 1/total

def outward_decimal(interval, digits=16):
    scale = 10**digits
    a,b = interval
    i = (a*scale).numerator//(a*scale).denominator
    r = b*scale
    j = -((-r.numerator)//r.denominator)
    def fmt(k):
        return f'{k//scale}.{k%scale:0{digits}d}'
    assert Q(i,scale) <= a <= b <= Q(j,scale)
    return [fmt(i),fmt(j)]

def main():
    t = Q(1,8)
    M = 8
    x = t*(M+1)**2
    tail = exp_minus_interval(x)
    assert tail[1]-tail[0] < Q(1,10**30)
    assert tail[1] < Q(401,10**7)
    # Scalar inversion symmetry and Fourier cutoff exact checks.
    modes = list(product(range(-M,M+1),repeat=3))
    assert len(modes)==(2*M+1)**3
    set_modes = set(modes)
    assert all(tuple(-z for z in k) in set_modes for k in modes)
    assert all(sum(z*z for z in k)==sum((-z)**2 for z in k) for k in modes)
    # Antiperiodic scalar modes on a 2pi-circle, with frequency m+1/2.
    twisted_energies=[(Q(m)+Q(1,2))**2 for m in range(-M,M)]
    assert min(twisted_energies)==Q(1,4)
    # Synthetic density on a unit-angle torus: f=2+cos(x1)+sin(2*x2)/2.
    # Orthogonality gives ||S_t f - mean(f)||^2 = (1/2)e^(-2t)+(1/8)e^(-8t).
    a=exp_minus_interval(2*t)
    b=exp_minus_interval(8*t)
    energy=(a[0]/2+b[0]/8,a[1]/2+b[1]/8)
    assert energy[1] < Q(5,8)
    result={
      'scope':'Dimensionless mathematical benchmark, not uranium simulation',
      'arithmetic':'exact rational Taylor enclosures; outward decimal reporting',
      'heat_time':'1/8', 'cutoff_M':M,'retained_modes':len(modes),
      'sharp_L2_operator_tail_interval':outward_decimal(tail),
      'tail_rational_width_lt':'1e-30',
      'scalar_inversion_checks':'PASS (all retained modes)',
      'twisted_circle_minimum_eigenvalue':'1/4 (dimensionless)',
      'synthetic_density_mean':'2',
      'synthetic_density_initial_variance':'5/8',
      'synthetic_density_smoothed_variance_interval':outward_decimal(energy),
      'all_assertions':'PASS'
    }
    out=Path(__file__).with_name('verification_r1.json')
    out.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
if __name__=='__main__': main()
