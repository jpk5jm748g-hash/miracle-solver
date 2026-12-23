"""Exact rational enclosure of R07 analytic inequalities (not numerical quadrature)."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json
ROOT=Path(__file__).resolve().parents[1]
# pi < 22/7; sqrt enclosure by integer arithmetic.
pi=F(22,7);t=F(64);theta=F(1,2);mu=F(4,5);V=F(8,5);U=F(1,4);lam=F(1,8)
def sqrt_upper(x):
 scale=10**15; z=isqrt((x.numerator*scale**2)//x.denominator)
 return F(z+1,scale)
a2=(U*U*F(8,9)+2*U*lam/3+lam*lam)/(t*t)
m2=(mu*mu+pi*pi*theta*theta)/(12*t*t)
m4=(mu**4/5+2*mu*mu*pi*pi*theta*theta/3+7*pi**4*theta**4/15)/(16*t**4)
def loss(x,y):return (F(2,3)*sqrt_upper(x)+4*sqrt_upper(a2/3))**2+16*y
L=1-loss(m2,m4);P=1-(m2+a2+m4)/L
m2s=(V*V+pi*pi*theta*theta/3)/(4*t*t);m4s=(V**4+2*V*V*pi*pi*theta*theta+7*pi**4*theta**4/15)/(16*t**4)
epsc=((sqrt_upper(m2s)+sqrt_upper(a2))**2+m4s)/2;epsb=loss(m2s,m4s)+epsc
x=F(1547,10000);k=3-2*epsb
lower=x*(1-3*x-epsb*(1-x)-epsc*(1+3*x))/(1+x+epsc*(1-x)); upper=k*(sqrt_upper(1+1/k)-1)**2/(1-epsb)
# Decimal labels asserted by exact integer comparisons.
assert L>F('0.9997357') and P>F('0.9999142')
assert lower>F('0.0716827') and upper<F('0.0718655')
rows=dict(throughput_lower=L,polarization_lower=P,efficiency_lower=lower,efficiency_upper=upper,epsb_upper=epsb,epsc_upper=epsc)
out={k:dict(rational=str(v),decimal_display=float(v)) for k,v in rows.items()};out['asserted_decimal_enclosure']=dict(throughput_min='0.9997357',polarization_min='0.9999142',efficiency_min='0.0716827',efficiency_max='0.0718655');out['pi_upper']='22/7';out['sqrt_method']='scaled integer square root plus 1 at 10^15';out['oscillator_tail_at_K32']=str(F(1,3)**33)
(ROOT/'verification/r07_exact_bounds.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
