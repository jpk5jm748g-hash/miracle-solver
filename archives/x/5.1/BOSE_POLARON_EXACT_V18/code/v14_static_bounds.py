"""Exact rational static ideal-gas condensed-regime free-energy bounds."""
from fractions import Fraction as F
from math import isqrt,factorial
from pathlib import Path
import json
Q=10**12
R=Path(__file__).resolve().parents[1]
def atan(q,n=24):
 s=sum((F((-1)**i,(2*i+1)*q**(2*i+1)) for i in range(n)),F(0));t=s+F((-1)**n,(2*n+1)*q**(2*n+1));return min(s,t),max(s,t)
a,b=atan(5);c,d=atan(239);p=F(3141592653589793,10**15);P=p+F(1,10**15);assert p<=16*a-4*d<=16*b-4*c<=P
def sqrt_bounds(x):
 i=isqrt(x.numerator*Q**2//x.denominator);return F(i,Q),F(i+1,Q)
def down(x):return F(x.numerator*Q//x.denominator,Q)
def up(x):return F(-((-x.numerator*Q)//x.denominator),Q)
wlo=1/(2*P*sqrt_bounds(2*P)[1]);whi=1/(2*p*sqrt_bounds(2*p)[0]);g=F(50);rho=F(1,4);K=256
rc_lo=rc_hi=thermal_lo=F(0)
for k in range(1,K+1):
 sl,sh=sqrt_bounds(F(k));lo=wlo/(k*sh);hi=whi/(k*sl);rc_lo+=lo;rc_hi+=hi;thermal_lo+=g*lo/(1+k*g*whi)
rc_hi+=2*whi/16
assert rho>rc_hi
# capacity lower from V2, upper from V4 trial radius=2, m=sigma=1
sqrt2pi_hi=sqrt_bounds(2/p)[1];c_lo=g/(1+g*sqrt2pi_hi/(2*p))
exp2_lower=sum((F(2)**j/factorial(j) for j in range(40)),F(0));c_hi=4*P+g*sqrt2pi_hi*F(5,2)/exp2_lower
assert c_lo>0 and c_hi<g
F_lo=(rho-rc_hi)*c_lo+thermal_lo;F_hi=(rho-rc_hi)*c_hi+g*rc_hi
out={"parameters":"static ideal bath, m=beta=sigma=1,g=50,rho=1/4","K":K,"critical_density_lower":str(down(rc_lo)),"critical_density_upper":str(up(rc_hi)),"capacity_lower":str(down(c_lo)),"capacity_upper":str(up(c_hi)),"free_energy_lower":str(down(F_lo)),"free_energy_upper":str(up(F_hi)),"display":[float(down(F_lo)),float(up(F_hi))]}
(R/'verification/v14/STATIC_CONDENSED_BOUNDS.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
