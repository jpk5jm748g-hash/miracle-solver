"""Rational interval certificate. No approximate solver is a trust dependency."""
from fractions import Fraction as F
from pathlib import Path
import json
p,b,q,r,lam=map(F, ['1.3646','4.2173','6.1056','-18.007','1.34027255'])
S=128; step=2000; bound=F(-61,1000)
def expneg_upper(x):
    t=y=F(1)
    for j in range(1,25):
        t*=x/j; y+=t
    return 1/y
# interval operations, independent of derivative monotonicity
# c(s)=-2 d log f(s)/ds; ell = 3c + 2s c' - 3s*c^2/2 - lam exp(-s/2)
# r<0, other parameters positive. c>=0 follows p(s+b)^2+q(s+b)+r>0.
assert p*b*b+q*b+r>0 and p>0 and q>0 and r<0
worst=F(100)
# Fine subdivision only near the potential range, coarser after s=16.
for start,stop,n in [(0,16,2000),(16,128,100)]:
    for i in range(start*n,stop*n):
        l,h=F(i,n),F(i+1,n); a,z=l+b,h+b
        clo=p/z+q/z**2+r/a**3
        chi=p/a+q/a**2+r/z**3
        cpl=-p/a**2-2*q/a**3-3*r/z**4
        assert chi>=0
        lower=3*clo+min(2*l*cpl,2*h*cpl)-F(3,2)*h*chi**2-lam*expneg_upper(l/2)
        assert lower>=bound,(i,n,float(lower))
        worst=min(worst,lower)
# On tail c>=0, c<=p/s+q/s**2, c'>=-p/s**2-2q/s**3
# Hence a lower bound by replacing s by S in all negative terms.
tail=-2*p/S-4*q/S**2-F(3,2)*(p+q/S)**2/S-lam*expneg_upper(F(S,2))
assert tail>=bound
out=dict(p=str(p),b=str(b),q=str(q),r=str(r),lambda_=str(lam),bins=43200,radial_bound=str(bound),trimer_bound=str(2*bound),worst_bin=float(worst),tail=float(tail))
root=Path(__file__).resolve().parents[1]
(root/'verification/v10/TRIMER_LOWER.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
