"""Rational outward bounds for the all-density ideal-gas insertion energy.
Uses Machin pi intervals, integer square roots, integral-test series tails.
All assertions and final enclosure endpoints use exact Fraction arithmetic.
"""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json
R=Path(__file__).resolve().parents[1]; Q=10**12; K=512
def atan(q,n=24):
 s=sum((F((-1)**i,(2*i+1)*q**(2*i+1)) for i in range(n)),F(0));t=s+F((-1)**n,(2*n+1)*q**(2*n+1));return min(s,t),max(s,t)
a,b=atan(5);c,d=atan(239);p=F(3141592653589793,10**15);P=p+F(1,10**15);assert p<=16*a-4*d<=16*b-4*c<=P
def sq(x):
 i=isqrt(x.numerator*Q**2//x.denominator);return F(i,Q),F(i+1,Q)
def down(x):return F(x.numerator*Q//x.denominator,Q)
def up(x):return F(-((-x.numerator*Q)//x.denominator),Q)
wlo=1/(2*P*sq(2*P)[1]);whi=1/(2*p*sq(2*p)[0]);Ihi=2*whi/sq(F(2))[0]
rows=[]; rlo=rhi=F(0);qs=[]
for k in range(1,K+1):
 l,h=sq(F(k));a=wlo/(k*h);b=whi/(k*l);qs.append((k,a,b));rlo+=a;rhi+=b
rlo+=2*wlo/sq(F(K+1))[1];rhi+=2*whi/sq(F(K))[0];rho=F(1,4);assert rhi<rho
for g in (F(4),F(12)):
 alo=g/(1+2*g*Ihi);thermal_lo=sum((g*l/(1+k*g*whi) for k,l,h in qs),F(0));flo=(rho-rhi)*alo+thermal_lo;fhi=g*rho
 assert 0<flo<=fhi
 rows.append({'g':str(g),'capacity_lower':str(down(alo)),'capacity_upper':str(g),'free_energy_lower':str(down(flo)),'free_energy_upper':str(fhi),'display':[float(down(flo)),float(fhi)]})
out={'model':'mobile or static ideal gas, beta=m=sigma=1, rho=1/4','K':K,'rho_c_interval':[str(down(rlo)),str(up(rhi))],'rho_c_display':[float(down(rlo)),float(up(rhi))],'records':rows,'arithmetic':'exact rational bounds, uniform in continuous periodic impurity paths'}
(R/'verification/v15/CAPACITY_BOUNDS.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
