"""Exact pointwise kernel checks against the binomial commutator, and
independent scalar energy-averaging checks. No infrared extrapolation."""
from r24_hermite_moments import *
from math import comb
import numpy as np
from scipy.integrate import quad
@lru_cache(None)
def herm(n,x):
    if n==0:return 1
    if n==1:return x
    return x*herm(n-1,x)-(n-1)*herm(n-2,x)
def xi(p):return ((19*p[0]+23*p[1]+29*p[2]+7*p[0]*p[1]+11*p[2]*p[0])%5)-2
def step(row,s,kind):
    out={}
    for p,A in row.items():
        if kind=='h':
            onsite=add(sc(Z,(-4,0)),((2*s*xi(p),0),ZERO,ZERO,(2*s*xi(p),0)))
            insert(out,p,mat(A,onsite))
        for j,sg,e in DIRS:
            if kind=='k' and j!=2:continue
            B=hop(p[0],j,sg)
            if kind=='k':B=sc(B,(0,sg))
            insert(out,plus(p,e),mat(A,B))
    return out
def direct(n,x,s):
    start={(x,0,0):(ONE,ZERO,ZERO,ONE)}; out={}
    for j in range(n+1):
        r=start
        for _ in range(n-j):r=step(r,s,'h')
        r=step(r,s,'k')
        for _ in range(j):r=step(r,s,'h')
        for p,A in r.items():insert(out,p,sc(A,((-1)**j*comb(n,j),0)))
    return out
def evaluation(row,x,s):
    origin=(x,0,0);out={}
    for (v,H,d),A in row.items():
        w=s**d*prod(herm(m,xi(plus(origin,p))) for p,m in H)
        if w:insert(out,plus(origin,v),sc(A,(w,0)))
    return out
rows=initial(); checks=[]
for n in range(7):
    for x in range(4):
        for s in (1,2):
            got=evaluation(rows[x],x,s); ref=direct(n,x,s)
            assert got==ref,(n,x,s)
            checks.append({'n':n,'origin':x,'s':s,'nonzero_blocks':len(ref),'exact':True})
    if n<6:rows=advance(rows)
# Independent scalar checks for interval-length identity and Abel/step kernels.
# Finite spectral atoms test the smooth chemical-potential integration, not the bulk limit.
rng=np.random.default_rng(241130); scals=[]
for j in range(8):
    a,b=sorted(rng.normal(size=2)); width=b-a; eta=.3+.1*j; T=.4+.2*j
    g=lambda e:np.exp(-e*e/2)/np.sqrt(2*np.pi)
    from scipy.special import ndtr
    q=lambda mu:(ndtr((mu-a)/eta)-ndtr((mu-b)/eta))/width
    value=quad(q,-np.inf,np.inf,epsabs=1e-11)[0]; assert abs(value-1)<1e-9
    sharp=quad(g,a,b,epsabs=1e-12)[0]/width
    avg=quad(lambda u:g(a+u*width),0,1,epsabs=1e-12)[0]; assert abs(sharp-avg)<1e-11
    stepkernel=(1-np.cos(width*T))/(T*width**2)
    integral=abs(np.expm1(1j*width*T)/(1j*width))**2/(2*T)
    assert abs(stepkernel-integral)<1e-10
    scals.append({'width':width,'smooth_weight_integral':value,'sharp_test_error':abs(sharp-avg),'displacement_identity_error':abs(stepkernel-integral)})
root=Path(__file__).resolve().parents[1]
(root/'data'/'r24_checks.json').write_text(json.dumps({'kernel_checks':checks,'scalar_checks':scals,'exact_kernel_count':len(checks),'scalar_count':len(scals)},indent=2)+'\n')
print('PASS',len(checks),len(scals))
