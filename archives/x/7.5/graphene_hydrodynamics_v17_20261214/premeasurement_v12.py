"""V12: elementary exact rational interval brackets and floating-point identity tests.
No external solver; no experimental data or full lattice collision inversion.
"""
from fractions import Fraction as F
from math import isqrt, factorial
from pathlib import Path
import json, math, numpy as np
ROOT=Path(__file__).resolve().parent
# Elementary rational interval arithmetic, no numerical-library directed rounding.
class IV:
    def __init__(self,a,b=None): self.a=F(a); self.b=F(a if b is None else b); assert self.a<=self.b
    @staticmethod
    def cv(x): return x if isinstance(x,IV) else IV(x)
    def __add__(self,o): o=self.cv(o); return IV(self.a+o.a,self.b+o.b)
    __radd__=__add__
    def __neg__(self): return IV(-self.b,-self.a)
    def __sub__(self,o): return self+-self.cv(o)
    def __rsub__(self,o): return self.cv(o)+-self
    def __mul__(self,o):
        o=self.cv(o); a=[self.a*o.a,self.a*o.b,self.b*o.a,self.b*o.b]; return IV(min(a),max(a))
    __rmul__=__mul__
    def __truediv__(self,o):
        o=self.cv(o); assert o.a*o.b>0; return self*IV(1/o.b,1/o.a)
    def sq(self):
        return IV(0 if self.a<=0<=self.b else min(self.a**2,self.b**2),max(self.a**2,self.b**2))
    def sign(self): return 1 if self.a>0 else -1 if self.b<0 else 0
S=10**30; m=isqrt(3*S*S); sqrt3=IV(F(m,S),F(m+1,S))
assert sqrt3.a**2<3<sqrt3.b**2
# Alternating Taylor brackets on [0,1]; rational endpoint evaluation.
def trig_point(x,odd):
    assert 0<=x<=1
    a=sum(((-1)**j*x**(2*j+odd)/factorial(2*j+odd) for j in range(10)),F(0)); b=a+x**(20+odd)/factorial(20+odd)
    return IV(a,b)
def sin(x):
    x=IV.cv(x); return IV(trig_point(x.a,1).a,trig_point(x.b,1).b)
def cos(x):
    x=IV.cv(x); return IV(trig_point(x.b,0).a,trig_point(x.a,0).b)
rows=[]
for u in [F(1,100),F(1,200),F(1,400),F(1,800)]:
    x=sqrt3*u/2
    c=(-cos(x)+sqrt3*sin(x))/2
    em3=1-cos(3*x)+sqrt3*sin(3*x)
    ep=cos(x)+sqrt3*sin(x)-1
    target=(em3-ep)/2
    assert c.b<0 and ep.a>0 and target.a>0
    def d(y): return target.sq()-((1+2*c).sq()+4*c*(cos(IV(F(3,2)*y))-1))
    lo,hi=F(0),u
    assert d(lo).sign()==1 and d(hi).sign()==-1
    for _ in range(34):
        mid=(lo+hi)/2; z=d(mid).sign(); assert z!=0
        if z>0: lo=mid
        else: hi=mid
    assert d(lo).sign()==1 and d(hi).sign()==-1
    # decimal endpoints rounded out by integer operations
    scale=10**14; lower=lo.numerator*scale//lo.denominator; upper=-((-hi.numerator*scale)//hi.denominator)
    fmt=lambda n:f'{n//scale}.{n%scale:014d}'
    rows.append(dict(u=str(u),root_lo=fmt(lower),root_hi=fmt(upper),exact_lo=str(lo),exact_hi=str(hi),normalized_ratio=float((lo+hi)/2)/float(u)**1.5))
# Exact rational single-orbital contact benchmarks (identical lead hoppings).
contacts=[]
for w in [F(1),F(1,2),F(1,4),F(1,10),F(0)]:
    T=4*w*w/(1+w*w)**2
    contacts.append(dict(coupling_ratio=str(w),transmission=str(T),decimal=float(T)))
# Lattice Dirac energy bound, numerical cross-check only.
rng=np.random.default_rng(20261201)
q=rng.normal(size=(10000,2)); q*=rng.uniform(1e-5,.4,size=(len(q),1))/np.linalg.norm(q,axis=1)[:,None]
delta=np.array([[0.,1.],[np.sqrt(3)/2,-.5],[-np.sqrt(3)/2,-.5]])
K=np.array([4*np.pi/(3*np.sqrt(3)),0.]); exact=np.abs(np.exp(1j*(q+K)@delta.T).sum(axis=1)); approx=1.5*np.linalg.norm(q,axis=1)
ratio=np.abs(exact-approx)/(.75*np.sum(q*q,axis=1)); assert max(ratio)<1+1e-8
# Cross-band momentum exchange: two equal-radius opposite-band pairs.
P=np.array([.5,0.]); p=P/2+np.array([0.,.125]); q1=P-p; r=P/2+np.array([0.,.25]); s=P-r
assert abs(np.linalg.norm(p)-np.linalg.norm(q1)-np.linalg.norm(r)+np.linalg.norm(s))<1e-14
transfer=np.linalg.norm(r-p); energy=abs(np.linalg.norm(r)-np.linalg.norm(p)); assert 0<energy<transfer<1
# Verify general finite-dimensional passive scattering identity, independent floating point.
maxunit=0.
for _ in range(300):
    A=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4)); A=(A+A.conj().T)/2
    C=rng.normal(size=(4,5))+1j*rng.normal(size=(4,5)); C=C/3
    G=np.linalg.inv(A+1j*C@C.conj().T/2); S0=np.eye(5)-1j*C.conj().T@G@C
    maxunit=max(maxunit,float(np.linalg.norm(S0.conj().T@S0-np.eye(5),ord=2)))
assert maxunit<1e-10
out=dict(scope='rational Auger root enclosures; exact contact benchmarks; independent floating point identities, not full physical viscosity',auger=rows,contact=contacts,dirac_samples=len(q),max_dirac_bound_ratio=float(max(ratio)),cross_band={'transfer':float(transfer),'energy':float(energy)},scattering_unitarity_samples=300,max_unitarity_error=maxunit)
(ROOT/'premeasurement_v12.json').write_text(json.dumps(out,indent=2)+'\n')
lines='\n'.join(f"${r['u']}$ & {r['root_lo']} & {r['root_hi']} & {r['normalized_ratio']:.7f} \\\\" for r in rows)
(ROOT/'v12_results.tex').write_text(r'''\begin{table}[htbp]\centering\small
\caption{Certified nearest-neighbor lattice Auger roots. $u=a_0s$ and $v=a_0y$. Endpoints are outward-rounded decimal representations of exact rational brackets. The ratio is an ordinary floating-point diagnostic, approaching $\sqrt{2}$.}
\begin{tabular}{rrrr}\toprule
$u$ & Lower $v$ & Upper $v$ & $v/u^{3/2}$\\\midrule
'''+lines+r'''
\bottomrule\end{tabular}\end{table}
'''+f"The Dirac energy bound was cross-checked at {len(q):,} random momenta (maximum normalized error {max(ratio):.6f}); the passive scattering identity was checked for 300 finite matrices (maximum spectral-norm defect {maxunit:.2e}). These floating-point checks are not additional interval certificates.\n")
print(json.dumps(out,indent=2))
