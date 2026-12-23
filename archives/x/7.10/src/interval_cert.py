#!/usr/bin/env python3
"""EXACT-rational interval certificate; does not rely on floating-point eigensolvers.
π from Machin identity and alternating arctangent; cosine alternating Taylor.
All inequalities use Fraction, with explicit residual brackets.
"""
from fractions import Fraction as Q
from math import isqrt
from decimal import Decimal,localcontext,ROUND_FLOOR,ROUND_CEILING
import json

def atan_bounds_recip(q, n=80):
    x=Q(1,q);S=Q(0)
    for j in range(n): S+= (-1)**j*x**(2*j+1)/(2*j+1)
    rem=x**(2*n+1)/(2*n+1)
    return (S,S+rem) if n%2==0 else (S-rem,S)

def pi_bounds(n=80):
    a,b=atan_bounds_recip(5,n)
    c,d=atan_bounds_recip(239,n)
    return 16*a-4*d,16*b-4*c

def cos_taylor_bounds(x,n=28):
    assert Q(0)<=x<=Q(2)
    S=Q(0); powx=Q(1);fact=1
    for j in range(n):
        if j: powx*=x*x;fact*=(2*j-1)*(2*j)
        S+=((-1)**j)*powx/fact
    remainder=powx*x*x/(fact*(2*n-1)*(2*n))
    return (S,S+remainder) if n%2==0 else (S-remainder,S)

def cos_pi_rational_bounds(num,den,pi_int=None):
    if pi_int is None: pi_int=pi_bounds()
    a,b=pi_int
    # cosine decreasing in [0,pi/2] for the chosen angles
    xlo=num*a/den; xhi=num*b/den
    lo,_=cos_taylor_bounds(xhi)
    _,hi=cos_taylor_bounds(xlo)
    assert lo<=hi
    return lo,hi

def sqrt_bound_int(k, scale=10**45):
    root=isqrt(k*scale*scale)
    return Q(root,scale),Q(root+1,scale)

def decimal_out(v,rounding,prec=43):
    with localcontext() as ctx:
        ctx.prec=prec;ctx.rounding=rounding
        return str(Decimal(v.numerator)/Decimal(v.denominator))

def interval_info(a,b):
    assert a<=b
    return {'lower':decimal_out(a,ROUND_FLOOR),'upper':decimal_out(b,ROUND_CEILING)}

def certify():
    pi=pi_bounds()
    cpiN=cos_pi_rational_bounds(1,12,pi)
    cpi4=cos_pi_rational_bounds(1,4,pi)
    k=Q(7);kt=Q(1,25);kl=Q(3,10);kp=Q(1,20)
    g=Q(12,5);B=4*kt+4*kl+2*kp
    vlo,vhi=(t*Q(1,25) for t in sqrt_bound_int(8))
    # theta contribution = 2 kt (1-cos(π/4)); toroidal shift =2 kl (1-cos(π/12))
    theta_lo=2*kt*(1-cpi4[1]);theta_hi=2*kt*(1-cpi4[0]);
    shift_lo=2*kl*(1-cpiN[1]);shift_hi=2*kl*(1-cpiN[0])
    # q=π/12, angle q/2=π/24
    lam0_lo=k+theta_lo+2*kp;lam0_hi=k+theta_hi+2*kp
    lam1_lo=lam0_lo+shift_lo;lam1_hi=lam0_hi+shift_hi
    gap_lo=g-B-2*vhi;gap_hi=g-B-2*vlo
    assert gap_lo>Q(713,1000),'Global gap lower bound >0.713 [N/m]'
    assert shift_lo>Q(2,100) and shift_hi<Q(21,1000)
    return {'pi':interval_info(*pi),'cos_pi_over_12':interval_info(*cpiN),
            'untwisted_odd_edge_lambda_N_per_m':interval_info(lam0_lo,lam0_hi),
            'twisted_odd_edge_lambda_N_per_m':interval_info(lam1_lo,lam1_hi),
            'exact_odd_edge_shift_N_per_m':interval_info(shift_lo,shift_hi),
            'center_coupling_operator_norm_N_per_m':interval_info(vlo,vhi),
            'global_edge_to_bulk_gap_N_per_m':interval_info(gap_lo,gap_hi),
            'gap_rational_assertion':'>713/1000 N/m',
            'strict_positivity_proved':True,
            'method':'Machin pi arctan alternating rational bounds; alternating cosine Taylor; integer sqrt bracketing.'}

if __name__=='__main__': print(json.dumps(certify(),indent=2))
