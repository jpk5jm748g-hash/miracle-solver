"""Independent exact-arithmetic checker; no NumPy, solver or floating-point decisions."""
import json
from pathlib import Path
from fractions import Fraction as Q
path=Path(__file__).resolve().parents[1]/'data'/'verification_v6.json'
z=json.loads(path.read_text())['adaptive_two_use']['fractions']
f={k:Q(v) for k,v in z.items()}; p,t,a,b,d,lam,y0,y1,y2=(f[k] for k in ['p','t','a','b','d','lam','y0','y1','y2'])
eta=Q(19,20); q=1-eta; A=1-p; B=eta*p; s=A+B; v=a+2*b+d; w=b+d
psd=lambda a,b,d:a>=0 and d>=0 and a*d-b*b>=0
assert 0<p<1 and 0<t<q*p and 0<v<s and p+v+t<=1 and lam>=0
assert psd(a,b,d) and psd(A-a,-b,B-d)
h=B-q*w+eta*v; den=s-q*v; e=q*p-q*t
# Supporting-plane coefficients via linear lower bounds on each quadratic-over-linear term.
# x^2/y >= 2 r x - r^2 y for any rational r and y>=0 (extended at y=0).
r=h/den; u=w/v; l=t/e
const=r*r
GP=eta-2*r*eta-r*r*q+eta*eta*l*l*q
GV=eta-2*r*eta-r*r*q+q*u*u
GW=2*eta+2*r*q-2*q*u
GT=eta-2*eta*eta*l-eta*eta*l*l*q
lo=4*(B+eta*(v+2*w)-h*h/den-q*w*w/v+eta*t-eta*eta*t*t/e)
H0=GV-lam; H1=H0+GW/2; H2=H0+GW
assert psd(y0,y1,y2) and psd(y0-H0,y1-H1,y2-H2)
hi=4*(const+lam+max(y0,GP-lam+eta*y2+q*max(Q(0),GT-lam)))
assert lo==f['lower'] and hi==f['upper'] and hi>=lo
assert hi-lo<Q(9,10**6)
assert lo>Q(2888,761)
print('PASS: exact feasible two-use protocol, exact global dual upper bound, gap < 9e-6; previous witness exceeded.')
print('lower',float(lo),'upper',float(hi),'gap',float(hi-lo))
