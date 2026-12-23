#!/usr/bin/env python3
"""Exact rational checks of conservative analytic bounds (not physical calibration)."""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
import json
D=Path(__file__).resolve().parents[1]/'data'
def arctan_bounds(q,n):
    s=sum(((-1)**j*q**(2*j+1)/F(2*j+1) for j in range(n)),F(0)); next_term=(-1)**n*q**(2*n+1)/F(2*n+1)
    return min(s,s+next_term),max(s,s+next_term)
a0,a1=arctan_bounds(F(1,5),24);b0,b1=arctan_bounds(F(1,239),10)
pi0,pi1=F('3.14159265358979'),F('3.14159265358980')
assert pi0<16*a0-4*b1<16*a1-4*b0<pi1
# Duration interval covers the computed candidate, can also be used as a specification.
t0,t1=F('0.314042055'),F('0.314042058'); a=F('9.8');b=F('10.201961');d=F('.2')
assert b*b>F('10.2')**2+d*d
x=max(pi1/2-a*t0/2,b*t1/2-pi0/2);assert 0<x<F('0.1')
# cos^2(x) >= 1-x^2+x^4/3-2*x^6/45 by alternating Taylor, monotonic for this interval.
unit=a*a/(a*a+d*d)*(1-x*x+x**4/3-2*x**6/45)
# Delta >=0.49 eV, kBT <0.026 eV: exponent >17. exp(17)>8e6.
assert F('.49')/F('.026')>17 and sum(F(17**j,factorial(j)) for j in range(35))>8000000
# Thus .008*exp(-17) < 1e-9 ns^-1.
exact=unit-t1*F('1.5')*(F('.016')+F('.000000001'))
p=F('.991024');assert exact>p
s=F('.999');f=F('.001');g=p*s*s; bad=(1-p)*f*f;a=g+bad;K=4
Y=g*sum((1-a)**i for i in range(K)); union=1-1000*(1-Y)
assert Y>F('.9999999765') and union>F('.9999765')
res={'continuous_p_floor':'0.991024','rational_expression_decimal':float(exact),'correct_yield_lower_at_p_floor':float(Y),'all_1000_union_lower_at_p_floor':float(union),'certificate':'PASS: exact rational arithmetic; analytic hypotheses as in paper; no hardware or continuum rounding claim'}
(D/'rational_certificate.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
