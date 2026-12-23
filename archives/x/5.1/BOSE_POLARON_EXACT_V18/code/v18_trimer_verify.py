"""Independent exact integer Rayleigh quotient for the V11 symmetric Gaussian trial."""
from math import isqrt
from fractions import Fraction as F
from pathlib import Path
import json
root=Path(__file__).resolve().parents[1]; data=json.loads((root/'verification/v18/trimer_trial.json').read_text()); D=20000000; scale=10**45; A=(scale*D**3)**2
lam=F('1.34027255');u=F('0.001');crit=json.loads((root/'verification/v5/resonance.json').read_text());assert lam<F(crit['critical_lambda_lower_exact'])
co={(r['a'],r['b'],r['d']):r['coef'] for r in data};assert len(co)==len(data);assert all(a>0 and a*d>b*b and c==co[d,b,a] for (a,b,d),c in co.items())
# Combine intervals with exact integer endpoints. Every rounding is outward.
def ov(det):
 assert det>0
 x=isqrt(A//(det**3));return x,x+1
def mul(iv,n,d=1):
 x,y=iv if n>=0 else iv[::-1];return x*n//d,-((-y*n)//d)
rows=list(co.items());nl=nh=hl=hh=0
for i,((a,b,d),ci) in enumerate(rows):
 for j in range(i+1):
  (e,f,k),cj=rows[j];v=ci*cj*(1 if i==j else 2);x,y,z=a+e,b+f,d+k;det=x*z-y*y
  t00=(2*a+b)*e+(2*b+a)*f;t01=(2*a+b)*f+(2*b+a)*k;t10=(2*b+d)*e+(2*d+b)*f;t11=(2*b+d)*f+(2*d+b)*k
  iv=ov(det);l,h=mul(iv,v);nl+=l;nh+=h
  l,h=mul(iv,3*(t00*z-(t01+t10)*y+t11*x)*v,2*D*det);hl+=l;hh+=h
  for dd,num,den in [((x+D)*z-y*y,-lam.numerator,lam.denominator),(x*(z+D)-y*y,-lam.numerator,lam.denominator),((x+D)*(z+D)-(y-D)**2,u.numerator,u.denominator)]:
   l,h=mul(ov(dd),num*v,den);hl+=l;hh+=h
assert nl>0 and hh<0
lo,hi=F(hl,nl),F(hh,nh);assert hi<F(-17813,10**8)
out={'basis':len(rows),'pair_integrals':len(rows)*(len(rows)+1)//2,'rayleigh_lower_exact':str(lo),'rayleigh_upper_exact':str(hi),'rayleigh_lower':float(lo),'rayleigh_upper':float(hi),'dimer_absent':True}
(root/'verification/v18/TRIMER_UPPER.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
