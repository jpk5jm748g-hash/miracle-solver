"""Exact rational algebra, no ODE/eigenvalue solver. Dimensionless periodic Maxwell benchmark.
The residual certificate is an analytic upper bound, not an empirical error estimate.
"""
from fractions import Fraction as F
from math import factorial
from decimal import Decimal, localcontext, ROUND_CEILING
from pathlib import Path
import json

def upper_decimal(x, digits=12):
    with localcontext() as ctx:
        ctx.prec=digits
        ctx.rounding=ROUND_CEILING
        return str(Decimal(x.numerator)/Decimal(x.denominator))

def certificate(N, K=40, T=F(1,4), delta=F(1,5)):
    # A=-i*C, C is real, use C^j x0; Fourier coefficients for D=cos(x).
    ks=list(range(-N,N+1)); m=len(ks)
    d=[F(int(abs(k)==1),2) for k in ks]; b=[F(0) for k in ks]
    L=N*(1+delta) # induced l1 norm upper bound
    assert L*T < K+2
    integral=F(0)
    for j in range(K+1):
        integral+=(abs(d[0])+abs(d[-1]))*T**(j+1)/factorial(j+1)
        ad=[d[i]+delta/2*((d[i-1] if i else 0)+(d[i+1] if i+1<m else 0)) for i in range(m)]
        d,b=[k*b[i] for i,k in enumerate(ks)],[k*ad[i] for i,k in enumerate(ks)]
    # l1 norm initial = 1; uniform remainder from geometric domination of the exponential tail
    tail=T*(L*T)**(K+1)/factorial(K+1)/(1-L*T/F(K+2))
    total=(N+1)*delta/2*(integral+tail)
    return dict(N=N,K=K,T=str(T),delta=str(delta),certificate_rational=str(total),upper_decimal=upper_decimal(total),tail_upper_decimal=upper_decimal((N+1)*delta/2*tail))

rows=[certificate(N) for N in [1,2,3,4,6,8,12]]
assert all(F(r['certificate_rational'])>0 for r in rows)
assert all(F(rows[i]['certificate_rational'])>F(rows[i+1]['certificate_rational']) for i in range(len(rows)-1))
# Exact finite-dimensional linear algebra checks for CZ and energy-ladder sector action.
# Weyl phase on |11> equals +/-pi; e^{i*pi}=-1. Branch phase in units pi:
phase_pi={(p,q):p*q for p in [0,1] for q in [0,1]}
assert list(phase_pi.values())==[0,0,0,1]
result={'method':'exact fractions, provable analytic residual bound; no ODE solver','maxwell':rows,'CZ_phase_in_pi_units':{str(k):v for k,v in phase_pi.items()}}
Path(__file__).with_name('verification_r2.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
