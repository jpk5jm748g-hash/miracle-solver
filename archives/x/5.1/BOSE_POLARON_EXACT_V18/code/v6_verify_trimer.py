"""Integer interval verifier for symmetric correlated-Gaussian trimer trial.
No NumPy/SciPy; all matrix elements have a common omitted positive factor.
"""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json
root=Path(__file__).resolve().parents[1]; dat=json.loads((root/'verification/v6/trimer_trial.json').read_text())
D=200000; S=10**32; lam=F(26805451,20000000); u=F(1,1000)
crit=json.loads((root/'verification/v5/resonance.json').read_text()); assert lam<F(crit['critical_lambda_lower_exact'])
coef={(r['a'],r['b'],r['d']):r['coef'] for r in dat}; assert len(coef)==len(dat)
assert all(a>0 and a*d>b*b and c==coef[d,b,a] for (a,b,d),c in coef.items())

def mul(a,b):return (a[0]*b[0]+a[1]*b[2],a[0]*b[1]+a[1]*b[3],a[2]*b[0]+a[3]*b[2],a[2]*b[1]+a[3]*b[3])
def iv_det(det):
    assert det>0
    x=isqrt((S*D**3)**2//det**3)
    return x,x+1

def scale(i,a):
    if a<0:i=i[::-1]
    l,h=(F(i[0])*a,F(i[1])*a)
    return l.numerator//l.denominator,-((-h.numerator)//h.denominator)

rows=list(coef.items()); nl=nh=hl=hh=0
for i,((a,b,d),ci) in enumerate(rows):
    if ci==0:continue
    for j in range(i+1):
        (e,f,k),cj=rows[j]
        if cj==0:continue
        v=ci*cj*(1 if i==j else 2)
        x,y,z=a+e,b+f,d+k; det=x*z-y*y
        # tr(A K B C^-1), K=[[1,1/2],[1/2,1]]
        T=mul(mul(mul((a,b,b,d),(2,1,1,2)),(e,f,f,k)),(z,-y,-y,x))
        kin=F(3*(T[0]+T[3]),2*D*det)
        ov=iv_det(det); n=scale(ov,v);nl+=n[0];nh+=n[1]
        terms=[scale(ov,kin*v),scale(iv_det((x+D)*z-y*y),-lam*v),scale(iv_det(x*(z+D)-y*y),-lam*v),scale(iv_det((x+D)*(z+D)-(y-D)**2),u*v)]
        hl+=sum(t[0] for t in terms); hh+=sum(t[1] for t in terms)
assert nl>0 and hh<0
lo=F(hl,nl); hi=F(hh,nh)
assert hi<F(-165,10**6) # rigorous negative Rayleigh quotient
out={'basis_size':len(rows),'lambda':str(lam),'u':str(u),'trial_rayleigh_lower_exact':str(lo),'trial_rayleigh_upper_exact':str(hi),'trial_rayleigh_interval_numeric':[float(lo),float(hi)],'ground_energy_upper_rational':'-165/1000000','ground_energy_lower_rational':str(-2*lam),'dimer_absent':True,'symmetry_exact':True}
(root/'verification/v6/trimer_certificate.json').write_text(json.dumps(out,indent=2)+'\n'); print(json.dumps(out,indent=2))
