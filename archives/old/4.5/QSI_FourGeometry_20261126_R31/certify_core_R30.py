"""R30: finite normal form, geometric form factors, and ring flux audit.
Numerical regressions are not thermodynamic phase certificates.
"""
from fractions import Fraction as F
import itertools, json
from pathlib import Path
import numpy as np
from scipy.linalg import expm, eigvalsh
from qsi_core import Diamond, PRIM, OFF, DELTA, fixed_flippable_ice

# (support size, per-site interaction norm); exact rational majorants.
def add(*xs): return (max(x[0] for x in xs), sum(x[1] for x in xs))
def scale(x,c): return (x[0],x[1]*abs(F(c)))
def br(a,b): return (a[0]+b[0],2*(a[0]+b[0])*a[1]*b[1])
def inv(a): return (7*a[0],11*a[1])
def av(a): return (7*a[0],7*a[1])
N=(4,F(4)); T=(2,F(6)); S1=inv(T)
F2=add(br(S1,T),scale(br(S1,br(S1,N)),F(1,2))); S2=inv(F2)
F3=add(br(S2,T),scale(br(S1,br(S2,N)),F(1,2)),scale(br(S2,br(S1,N)),F(1,2)),scale(br(S1,br(S1,T)),F(1,2)),scale(br(S1,br(S1,br(S1,N))),F(1,6)))
S3=inv(F3); D3=av(F3)
# expand formal polynomial sum_{k=0}^3 ad_S^k(H)/k!, coefficientwise
from math import factorial
sp={1:S1,2:S2,3:S3}; hp={0:N,1:T}; p=hp; c=F(0)
for k in range(1,4):
    d={}
    for i,a in sp.items():
        for j,b in p.items():
            z=br(a,b); d[i+j]=add(d[i+j],z) if i+j in d else z
    p=d
    c+=sum(v[1]/factorial(k) for j,v in p.items() if j>=4)
# integral fourth Taylor remainder, bound all |lambda|<=1
s=add(*sp.values()); h=add(N,T); tmp=h
for _ in range(4): tmp=br(s,tmp)
C=c+tmp[1]/24
assert C<5*10**82 and D3[1]<5*10**16

def comm(a,b): return a@b-b@a

def normal_form(n,t):
    diff=n[:,None]-n[None,:]; same=diff==0
    def avg(a): return a*same
    def inv(a): return np.divide(a,diff,out=np.zeros_like(a),where=~same)
    N=np.diag(n); s1=inv(t); f2=comm(s1,t)+comm(s1,comm(s1,N))/2; s2=inv(f2)
    f3=comm(s2,t)+(comm(s1,comm(s2,N))+comm(s2,comm(s1,N))+comm(s1,comm(s1,t)))/2+comm(s1,comm(s1,comm(s1,N)))/6
    s3=inv(f3); ds=[avg(t),avg(f2),avg(f3)]
    p=n==0; r=np.diag(np.divide(1.,n,out=np.zeros_like(n),where=n!=0))
    assert np.max(abs(ds[0][np.ix_(p,p)]))<1e-12
    err2=np.max(abs((ds[1]+t@r@t)[np.ix_(p,p)]))
    err3=np.max(abs((ds[2]-t@r@t@r@t)[np.ix_(p,p)]))
    assert max(err2,err3)<1e-11
    for sk,dk in zip((s1,s2,s3),ds):
        assert np.max(abs(sk+sk.conj().T))<1e-11 and np.max(abs(comm(N,dk)))<1e-11
    rows=[]
    for l in (.04,.02,.01,.005):
        unit=expm(l*s1+l*l*s2+l**3*s3); approx=N+sum(l**(k+1)*d for k,d in enumerate(ds))
        resid=float(np.linalg.norm(unit@(N+l*t)@unit.conj().T-approx,2))
        rows.append({'lambda':l,'residual':resid,'residual_over_lambda4':resid/l**4})
    assert all(rows[i]['residual']/rows[i+1]['residual']>12 for i in range(3))
    return {'second_residual':float(err2),'third_residual':float(err3),'samples':rows}

def cycle(n,phi):
    diag=[]; t=np.zeros((2**n,2**n),complex)
    for s in range(2**n):
        bits=[(s>>i)&1 for i in range(n)]
        diag.append(sum((bits[i]+bits[(i+1)%n]-1)**2 for i in range(n))//2)
        for i in range(n):
            j=(i+1)%n
            if bits[i]!=bits[j]: t[s^(1<<i)^(1<<j),s]=-np.exp(1j*phi*(1-2*bits[i]) if i==0 else 0j)
    return np.array(diag,dtype=float),t

rows=[]
for n in (6,8):
    for phi in (0,.7):
        h,t=cycle(n,phi); res=normal_form(h,t); res.update(n=n,phase=phi); rows.append(res)
        if n==6:
            # alternating ring flip, two disjoint matchings of 3 swaps
            R=np.diag(np.divide(1.,h,out=np.zeros_like(h),where=h!=0)); amp=(t@R@t@R@t)[42,21]
            assert abs(amp+6*(1+np.exp(-1j*phi)))<1e-10,(amp,phi)

# Fourier Gauss constraints: all ice states at L=2, several exact compatible q;
# at L=3,4 use constructive flippable ice configurations.
geom=[]
for L in (2,3,4):
    d=Diamond(L); ds=np.array([DELTA-(PRIM[a-1] if a else 0) for a in range(4)])
    states=d.ice_enumerate() if L==2 else [d.uniform_ice(),fixed_flippable_ice(d)]
    maxres=0.; count=0
    for h in [(1,0,0),(1,1,0),(1,1,1),(2,1,0)]:
        q=np.linalg.solve(PRIM,2*np.pi*np.array(h)/L)
        phases=np.exp(1j*d.rxyz@q).reshape(-1,4); alpha=ds@q/2
        for st in states:
            z=np.array([(st>>i&1)-.5 for i in range(4*L**3)]).reshape(-1,4)
            E=(phases*z).sum(axis=0)/np.sqrt(4*L**3)
            maxres=max(maxres,abs(np.exp(-1j*alpha)@E),abs(np.exp(1j*alpha)@E),abs(E.sum()-(1-np.cos(alpha))@E)); count+=1
    assert maxres<1e-10
    # Each contractible hexagon has zero vector change of physical moment.
    for seq,mask in d.contractible_hexagons():
        assert np.linalg.norm(sum((-1)**j*d.axes[e] for j,e in enumerate(seq)))<1e-12
    geom.append({'L':L,'checks':count,'gauss_max_residual':float(maxres),'hexagons':len(d.contractible_hexagons())})

out={'normal_form_majorants':{'D3_local':str(D3[1]),'C4':str(C),'support_S':[S1[0],S2[0],S3[0]]},'cycle_normal_forms':rows,'pyrochlore_geometry':geom}
Path('data/core_R30_certificate.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
