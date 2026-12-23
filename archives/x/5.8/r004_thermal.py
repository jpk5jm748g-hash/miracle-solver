"""Exact rational finite-temperature enclosure of R004 coupled oscillator.
Using H >= H_ref with frequencies (1,7/5), and ground bound from r004_temple.
No material-specific temperature/energy units. Avoid evaluating transcendental
functions in floating point in the bound itself.
"""
from fractions import Fraction as Q
from pathlib import Path
import json
P=Path(__file__).resolve().parent

def exp_minus_upper(x,n=96):
    assert x>=0
    t=s=Q(1)
    for k in range(1,n+1):t=t*x/k;s+=t
    return 1/s

a=Q(6,5); w1=Q(1); w2=Q(7,5)
rows=[]
for item in json.loads((P/'r004_temple.json').read_text())['rows']:
    lo,hi=Q(item["lower"]),Q(item["upper"])
    q=10**12; lo=Q(lo.numerator*q//lo.denominator,q); hi=Q(-(-hi.numerator*q//hi.denominator),q)
    for beta in [Q(5),Q(10),Q(20)]:
        assert a+w1>hi
        r=(exp_minus_upper(beta*(a+w1-lo))+exp_minus_upper(beta*(a+w2-lo)))/((1-exp_minus_upper(beta*w1))*(1-exp_minus_upper(beta*w2)))
        # Store a rational conservative rounded bound to avoid multi-megabyte fractions.
        # Rounding upwards, exactly.
        q=10**30; r=Q(-(-r.numerator*q//r.denominator),q)
        lower=lo-r/beta; upper=hi
        rows.append(dict(h=item['h'],beta=str(beta),lower=str(lower),upper=str(upper),lower_float=float(lower),upper_float=float(upper),width=float(upper-lower),tail_penalty_upper=float(r/beta)))
        print(item['h'],beta,f'[{float(lower):.10f},{float(upper):.10f}]',f'tail penalty {float(r/beta):.3e}')
(P/'r004_thermal.json').write_text(json.dumps(dict(method='exact rational harmonic spectral trace comparison and exponential Taylor upper bounds',rows=rows),indent=2)+'\n')
