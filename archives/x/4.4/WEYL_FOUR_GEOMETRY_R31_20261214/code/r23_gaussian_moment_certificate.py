"""R23 reproducibility: exact Gaussian word traces plus finite checks.
All energies are in units t=1. No external solver, no infrared extrapolation.
Bulk moments below use integer Gaussian arithmetic and Fraction, not samples.
The finite matrix tests are independent floating-point consistency checks.
"""
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, factorial, pi, sqrt, exp, log, ceil, prod
from pathlib import Path
from collections import defaultdict
import json
import numpy as np
from scipy.special import ndtr
from scipy.integrate import quad
from scipy.linalg import eigh

ROOT=Path(__file__).resolve().parents[1]
# Gaussian integers as pairs (real,imaginary); matrices are 4-tuples in row order.
z=(0,0); o=(1,0); I=(o,z,z,o); Z=(o,z,z,(-1,0))
def add(a,b):return (a[0]+b[0],a[1]+b[1])
def mul(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def sc(A,a):return tuple(mul(x,a) for x in A)
def adj(A):return tuple((A[j][0],-A[j][1]) for j in (0,2,1,3))
def mat(A,B):return tuple(add(mul(A[2*i],B[j]),mul(A[2*i+1],B[2+j])) for i in range(2) for j in range(2))
T=( (o,(0,-1),(0,-1),(-1,0)), (o,(-1,0),o,(-1,0)), Z ) # 2*T_j
PHASE=(o,(0,1),(-1,0),(0,-1))
AXES=((1,0,0),(0,1,0),(0,0,1))

def transitions(letter,p):
    if letter=='h':
        yield p,sc(Z,(-4,0)),False
        yield p,sc(I,(2,0)),True # factor s0*xi_p, scaled by 2
    for j,e in enumerate(AXES):
        if letter!='h' and j!=2:continue
        for sign in (1,-1):
            q=tuple(p[i]+sign*e[i] for i in range(3))
            phase=PHASE[(p[0] if sign==1 else q[0])%4] if j==1 else o
            a=sc(T[j],phase)
            if sign==-1:a=adj(a)
            if letter=='k':a=sc(a,(0,sign))
            if letter=='d':a=sc(a,(-1,0))
            yield q,a,False

@lru_cache(None)
def word_poly(word):
    """Exact coefficients of s0^j in T(word), normalized per lattice site."""
    n=len(word); totals=defaultdict(lambda:z)
    for x in range(4):
        origin=(x,0,0); counts={}
        def visit(i,p,A,power):
            if not any(a!=z for a in A):return
            if sum(abs(p[j]-origin[j]) for j in range(3))>n-i:return
            if i==n:
                if p!=origin or any(c%2 for c in counts.values()):return
                weight=prod(prod(range(1,c,2)) for c in counts.values())
                totals[power]=add(totals[power],mul(add(A[0],A[3]),(weight,0)))
                return
            for q,B,random in transitions(word[i],p):
                if random:counts[p]=counts.get(p,0)+1
                visit(i+1,q,mat(A,B),power+int(random))
                if random:
                    counts[p]-=1
                    if counts[p]==0:del counts[p]
        visit(0,origin,I,0)
    den=4*2**n
    return tuple((p,Q(v[0],den),Q(v[1],den)) for p,v in sorted(totals.items()) if v!=z)

def realword(word,s):
    p=word_poly(word); assert sum(c*s**i for i,_,c in p)==0,word
    return sum(a*s**i for i,a,_ in p)
def cmoment(j,s):
    return sum((-1)**a*comb(j,a)*realword('k'+'h'*(j-a)+'k'+'h'*a,s) for a in range(j+1))
def fstr(x):return str(x)

exact=[]
for s in [Q(0),Q(1,4),Q(1),Q(8)]:
    h2=realword('hh',s); h4=realword('hhhh',s); h6=realword('hhhhhh',s)
    m0=realword('kk',s); m2=cmoment(2,s); m4=cmoment(4,s)
    assert h2==13+2*s*s and m0==1 and realword('hd',s)==-1
    assert m2==4+2*s*s and m4==104+Q(83,2)*s*s+12*s**4 and m4>=m2*m2/m0
    assert h4>=h2*h2/2 and h6>=h4*h4/h2
    corr=m0-m2*m2/m4
    trials=[]
    for b in [Q(1,4),Q(1),Q(4)]:
        a=b*m0/(b*b*m0+m2); d=m2/(m4+b*b*m2)
        r2=m0*(1-b*a)**2-2*(1-b*a)*d*m2+d*d*m4+(a-b*d)**2*m2
        assert r2==m0-b*b*m0*m0/(b*b*m0+m2)-m2*m2/(m4+b*b*m2)
        assert 0<=r2<=m0
        trials.append(dict(b=fstr(b),a=fstr(a),d=fstr(d),residual_squared=fstr(r2),residual=float(sqrt(r2))))
    exact.append(dict(sigma_over_t=fstr(s),h2=fstr(h2),h4=fstr(h4),h6=fstr(h6),current_m0=fstr(m0),current_m2=fstr(m2),current_m4=fstr(m4),corrector_degree1_upper_squared=fstr(corr),trials=trials))

# Independent finite open boxes: deterministic trace-norm bound uses observed
# local factors, not the expected Gaussian inequality on a single sample.
sx=np.array([[0,1],[1,0]],complex);sy=np.array([[0,-1j],[1j,0]],complex);sz=np.diag([1.,-1.]); id2=np.eye(2)
hops=[(sz-1j*sx)/2,(sz-1j*sy)/2,sz/2]
from itertools import product
rng=np.random.default_rng(20261129)
def model(sigma):
    sites=list(product(range(4),range(2),range(2))); ids={p:i for i,p in enumerate(sites)}; N=len(sites)
    H=np.zeros((2*N,2*N),complex); K=H.copy(); D=H.copy(); cut=H.copy(); bonds=[]
    for p,i in ids.items():
        u=slice(2*i,2*i+2); H[u,u]=sigma*rng.normal()*id2-2*sz
        for j in range(3):
            q=tuple(p[l]+(l==j) for l in range(3))
            if q not in ids:continue
            v=slice(2*ids[q],2*ids[q]+2); Tj=hops[j]*(1j**p[0] if j==1 else 1)
            H[u,v]=Tj; H[v,u]=Tj.conj().T
            if j==2:K[u,v]=1j*Tj; K[v,u]=K[u,v].conj().T; D[u,v]=-Tj; D[v,u]=D[u,v].conj().T
            if p[0]//2!=q[0]//2:
                cut[u,v]=Tj;cut[v,u]=Tj.conj().T
                bonds.extend([(u,v,Tj),(v,u,Tj.conj().T)])
    return N,H,K,D,H-cut,cut,bonds

def trace1(A,N):return np.linalg.svd(A,compute_uv=False).sum()/N
def trace2(A,N):return np.linalg.norm(A,'fro')/sqrt(N)
finite=[]
for sigma in [.25,1.,8.]:
    N,H,K,D,Hp,B,bonds=model(sigma); E,U=eigh(H); P=(U*(E<0))@U.conj().T
    Ke=U.conj().T@K@U; w=E[:,None]-E[None,:]
    for b in [.25,1.,4.]:
        R=np.linalg.inv(H-1j*b*np.eye(2*N)); Rp=np.linalg.inv(Hp-1j*b*np.eye(2*N));
        actual=trace1(R-Rp,N)
        obs=sum(np.linalg.norm(R[:,u],'fro')*np.linalg.norm(Tj,2)*np.linalg.norm(Rp[v,:],'fro') for u,v,Tj in bonds)/N
        assert actual<=obs+1e-10 and actual<=trace1(B,N)/b**2+1e-10
        assert np.linalg.norm(R-Rp+R@B@Rp)<1e-10
        x=.5; V=1.; n=1
        co=[.5]+[0.]*(2*n+1)
        for j in range(n+1):
            co[2*j+1]=-(-1)**j*quad(lambda u:exp(-x*x*u*u/2)*u**(2*j),0,V,epsabs=1e-12)[0]/(pi*factorial(2*j+1))
        pval=np.polynomial.polynomial.polyval(E,co); Pp=(U*pval)@U.conj().T
        prep=np.linalg.norm((E<0).astype(float)-pval)/sqrt(N)
        # Exact finite-sample smooth-to-sharp error replaces the expectation bound.
        ep=np.linalg.norm((E<0).astype(float)-ndtr(-E/x))/sqrt(N)+sqrt(2)/pi*exp(-x*x*V*V/2)/(x*x*V*V)+V**(2*n+3)*np.linalg.norm(E**(2*n+3))/sqrt(N)/(pi*(2*n+3)*factorial(2*n+3))
        assert prep<=ep+1e-10
        # One-degree trial on the finite sample (independent finite moments).
        m0=np.sum(abs(Ke)**2)/N; m2=np.sum(abs(Ke)**2*w**2)/N; m4=np.sum(abs(Ke)**2*w**4)/N
        a=b*m0/(b*b*m0+m2); d=m2/(m4+b*b*m2)
        Ye=(a+1j*d*w)*Ke; Y=U@Ye@U.conj().T; Xe=Ke/(b-1j*w); X=U@Xe@U.conj().T
        rq=np.linalg.norm(Ke-(b-1j*w)*Ye,'fro')/sqrt(N)
        assert trace2(X-Y,N)<=rq/b+1e-10
        A=np.trace(Pp@(D-1j*(Y@K-K@Y))).real/N
        true=np.trace(P@(D-1j*(X@K-K@X))).real/N
        delta=sqrt(2)*(1+2/b)*ep+2*trace2(Pp,N)*rq/b
        assert abs(true-A)<=delta+1e-10
        mass=np.divide(abs(Ke)**2*((E[:,None]<0)!=(E[None,:]<0)),2*N*abs(w),out=np.zeros_like(w),where=abs(w)>1e-13)
        spectral=np.sum(2*b*b/(b*b+w*w)*mass)
        assert abs(true-spectral)<1e-10
        finite.append(dict(sigma=sigma,b=b,resolvent_error=actual,observed_bond_bound=obs,preparation_error=prep,preparation_bound=ep,residual=rq,scaled_abel=true,optical_scaled_abel=float(spectral),trial=A,certificate_error=delta))

# Scalar check of the arctangent preparation inequality and exact schedule.
scalars=[]
for s in [.25,1.,8.]:
    rho=1/(sqrt(2*pi)*s)
    for L in [4,64,1024]:
        eps=1/L; endpoint=2*quad(lambda e:(.5-np.arctan(e/eps)/pi)*np.exp(-e*e/(2*s*s))/(sqrt(2*pi)*s),0,np.inf)[0]*2
        bound=2*rho*eps+4*rho*eps/pi*log(L)+2*eps/pi
        assert endpoint<=bound+1e-10
        B=min(2,(4*rho+10/pi+(10+8/pi)*rho*log(L))/L)
        scalars.append(dict(sigma=s,L=L,arctangent_endpoint_error=endpoint,endpoint_bound=bound,log_cut_bound=B,old_cut_bound=min(2,2*sqrt(40*rho*6/L))))
schedule=[]
for j in [2,4,8,16,32]:
    L=4*j**4; N=ceil(8*j**4*log(j+1)); assert 2*exp(-N/(2*j**4))<=2/(j+1)**4*(1+1e-12)
    schedule.append(dict(j=j,L=L,N=N,old_L=4*j**6,old_N=j**6,site_count=L**3,old_site_count=(4*j**6)**3,probability_bound=2*exp(-N/(2*j**4))))
result=dict(exact_bulk_moments=exact,word_polynomials={w:[[i,str(a),str(b)] for i,a,b in word_poly(w)] for w in ['hh','hhhh','hhhhhh','kk','hd','khhk','khkh','khhhhk','khhhkh','khhkhh']},finite_consistency=finite,scalar_checks=scalars,schedule=schedule,scope='Exact rational Gaussian word moments; floating finite checks; no sharp Drude or dc limit computed. No external solver.',groups=len(exact)+len(finite)+len(scalars)+len(schedule))
(ROOT/'data'/'r23_verification.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({'groups':result['groups'],'exact_bulk':exact,'max_optical_identity_error':max(abs(r['scaled_abel']-r['optical_scaled_abel']) for r in finite)},indent=2))
