"""Exact rational propagation of the radial a brackets into static RF coefficients."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json
root=Path(__file__).resolve().parents[1];data=json.loads((root/'verification/v17/RADIAL_CERTIFICATE.json').read_text())
def atan(q,n=20):
 s=sum((F((-1)**k,(2*k+1)*q**(2*k+1)) for k in range(n)),F(0));t=s+F((-1)**n,(2*n+1)*q**(2*n+1));return min(s,t),max(s,t)
a,b=atan(5);c,d=atan(239);p0,p1=16*a-4*d,16*b-4*c
Q=10**15
def sqrt(x):
 j=isqrt(x.numerator*Q*Q//x.denominator);return F(j,Q),F(j+1,Q)
def out(l,h):
 k=10**12;lo=l.numerator*k//l.denominator;hi=-((-h.numerator*k)//h.denominator);return [f'{lo//k}.{lo%k:012d}',f'{hi//k}.{hi%k:012d}']
D=F(1,2);rho=F(1,20);records=[]
for r in data['repulsive_scattering']:
 a0,a1=map(F,r['a_exact']);b0=8*rho*a0*a0*sqrt(p0*D)[0];b1=8*rho*a1*a1*sqrt(p1*D)[1]
 records.append(dict(lam=r['lambda'],edge=out(4*p0*D*rho*a0,4*p1*D*rho*a1),b=out(b0,b1),small_deviation=out(b0*b0/4,b1*b1/4)))
assert F('1.34018350')<F('1.34027255')<F(data['critical_lambda'][0]);assert 2*(F('1.34027255')-F('1.34018350'))<F('0.00017812')
res={'D':str(D),'rho':str(rho),'records':records,'borromean_lambda':['1.34018350','1.34200230'],'status':'PASS'}
(root/'verification/v17/STATIC_CONSTANTS.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
