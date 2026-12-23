#!/usr/bin/env python3
"""Exact Fraction certificate: passive connector tolerance and Gaussian event.

No floating-point or approximate pi calculation is used for asserted lower
bounds. Input constraints: E=rho=L=1, omega=2*pi, K=K0(1+delta),
|delta| <= 1/10000, and relative Gaussian error delta=Z/50000.
"""
from fractions import Fraction as F
import math,json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
RES=ROOT/'results';RES.mkdir(exist_ok=True)

def pair(x):return f'{x.numerator}/{x.denominator}'

def certify():
    delta=F(1,10000)
    # b=beta/pi=sqrt(1-3delta), so b>=999/1000, b<=1001/1000.
    lower=F(999,1000);upper=F(1001,1000)
    assert lower**2 < 1-3*delta and upper**2>1+3*delta
    pi_upper=F(22,7)
    theta=pi_upper*(3*delta)/(1+lower)
    assert theta < F(1,2000)
    # A=(4+b*b)/(4b)=1/b+b/4, maximum by separate endpoint bounds.
    a_bound=1/lower+upper/4
    assert a_bound < F(63,50)
    # For kL=2 pi and beta L=pi+Delta, D=cos(beta L)-i A sin(beta L).
    # |t_-+1| <= |D+1|/|D| <= (Delta^2)/2+A |Delta|.
    # |D|>=1 exactly for real beta, A>=1.
    err=F(1,2)*F(1,2000)**2+F(63,50)*F(1,2000)
    assert err < F(1,1500)
    efficiency=(1-F(1,3000))**2
    assert efficiency>F(999,1000)
    # P(|Z|>5) <= 2 exp(-25/2). Construct a strict rational lower bound
    # for exp(25/2) from its positive Taylor partial sum.
    expsum=sum((F(25,2)**n)/math.factorial(n) for n in range(21))
    assert expsum>200000
    probability=1-F(2,1)/expsum
    assert probability >F(99999,100000)
    out={
        'relative_K_error_limit':pair(delta),
        'beta_over_pi_lower':pair(lower),'beta_over_pi_upper':pair(upper),
        'phase_error_upper_rational':pair(theta),
        'A_upper_rational':pair(a_bound),
        'tminus_plus_one_upper_rational':pair(err),
        'swapped_power_strict_lower':pair(efficiency),
        'swapped_power_strict_lower_decimal':format(float(efficiency),'.12f'),
        'gaussian_model':'delta=Z/50000, Z standard normal, event |Z|<=5',
        'gaussian_probability_strict_lower':pair(probability),
        'gaussian_probability_strict_lower_decimal':format(float(probability),'.12f'),
        'exp_25_over_2_lower':pair(expsum),
        'method':'only Fraction inequalities and lower positive Taylor polynomial; pi<22/7',
        'status':'CLOSED for exactly specified axial channel and spring model, NOT curved torus device'}
    (RES/'r7_rational_certificate.json').write_text(json.dumps(out,indent=2))
    return out

if __name__=='__main__':print(json.dumps(certify(),indent=2))
