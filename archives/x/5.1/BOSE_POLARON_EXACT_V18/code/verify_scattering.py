#!/usr/bin/env python3
"""Pure rational certified scattering length strong-coupling envelopes.
For isotropic Gaussian W, lambda=2mu g/((2pi)^{3/2}sigma),
 lower: a/sigma >= r - exp(r²/4)/sqrt(lambda),
 upper: a/sigma <= r + lambda (r+1/r) exp(-r²/2).
Exponential intervals from Taylor series with geometric remainder.
"""
from fractions import Fraction as F
from decimal import Decimal,localcontext
import json,os
ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
rows=[(100,F(2803,1000),F(3818,1000)),(10**4,F(3961,1000),F(4985,1000)),(10**8,F(5713,1000),F(6666,1000)),(10**12,F(7085,1000),F(7973,1000))]
def exp_enclose(x, n=120):
 assert x>=0 and x/(n+2)<F(1)
 S=F(1);term=F(1)
 for k in range(1,n+1):
  term=term*x/k;S+=term
 first=term*x/(n+1)
 rem=first/(1-x/(n+2))
 return S,S+rem

def floor_grid(x,decimals=10):
 d=10**decimals
 return F((x.numerator*d)//x.denominator,d)
def ceil_grid(x,decimals=10):
 d=10**decimals
 return F(-((-x.numerator*d)//x.denominator),d)
def fmt(x,n=10):
 with localcontext() as c:
  c.prec=50
  return f'{Decimal(x.numerator)/Decimal(x.denominator):.{n}f}'

certificate=[]
for lam,rl,ru in rows:
 assert int(lam**0.5)**2==lam
 # exp(r²/4) upper enters lower
 _,elhi=exp_enclose(rl*rl/4)
 low = rl-elhi/int(lam**0.5)
 # exp(-x)=1/exp(x), inverse upper uses the lower exp(x)
 el,eu=exp_enclose(ru*ru/2)
 upper = ru+F(lam)*(ru+1/ru)/el
 out_l=floor_grid(low);out_u=ceil_grid(upper)
 assert out_l<=low and upper<=out_u
 print('lambda=',lam,'r_lower=',fmt(rl,3),'r_upper=',fmt(ru,3),
       'CERTIFIED a/sigma [',fmt(out_l),',',fmt(out_u),']')
 certificate.append({'lambda':lam,'r_lower':str(rl),'r_upper':str(ru),
 'a_over_sigma_lower':fmt(out_l),'a_over_sigma_upper':fmt(out_u),
 'cert':'Taylor rational, remainder bounded by geometric series; lower from square barrier, upper from capacitary trial + Gaussian tail Mills bound'})
with open(os.path.join(ROOT,'verification','SCATTERING_RATIONAL.json'),'w') as f:json.dump(certificate,f,indent=2)
