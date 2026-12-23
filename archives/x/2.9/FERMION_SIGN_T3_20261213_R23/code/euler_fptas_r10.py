"""R10 connected-support counting and occupation sampler, reference implementation.
Double precision reference code; analytic truncation bounds do NOT include roundoff.
Input edges: (x,y,t_up,t_down) with Hermitian reverse hopping implicit.
Input onsite[x]: (U_x,v_x_up,v_x_down). Graph must be simple, max degree <=6.
For the improved even-torus bound, the caller must certify the graph embeds in
an even nearest-neighbor 3-torus with every circumference >=4.
"""
from itertools import combinations
from math import ceil, exp, log
import numpy as np
from scipy.linalg import expm
from scipy.special import logsumexp


def atomic_energies(onsite):
    U,vu,vd=np.asarray(onsite,float).T
    return np.array([U*(a-.5)*(b-.5)+vu*a+vd*b for a,b in [(0,0),(0,1),(1,0),(1,1)]]).T


def supports(edges,cutoff):
    inc={}
    for j,(x,y,*_) in enumerate(edges):
        inc.setdefault(x,set()).add(j);inc.setdefault(y,set()).add(j)
    layer={frozenset([j]) for j in range(len(edges))}
    for k in range(1,min(len(edges),cutoff)+1):
        yield from sorted(layer,key=lambda s:tuple(sorted(s)))
        if k==cutoff:break
        layer={S|{j} for S in layer for j in set.union(*(inc[x] for i in S for x in edges[i][:2]))-S}


def log_series(a):
    a=np.asarray(a)/a[0]; b=np.zeros_like(a)
    for k in range(1,len(a)):b[k]=a[k]-sum(j*b[j]*a[k-j] for j in range(1,k))/k
    return b


def mul(a,b,k):
    return [sum((a[j]@b[i-j] for j in range(i+1)),np.zeros_like(a[0])) for i in range(k+1)]


def local_series(onsite,edges,beta,k,M,pins):
    n=len(onsite); en=atomic_energies(onsite); shift=en.min(1).sum(); groups={}
    for s in range(1<<(2*n)):
        groups.setdefault(((s&((1<<n)-1)).bit_count(),(s>>n).bit_count()),[]).append(s)
    a=np.zeros(k+1,complex)
    for ss in groups.values():
        keep=[i for i,s in enumerate(ss) if all(2*(s>>x&1)+(s>>(n+x)&1)==p for x,p in pins.items())]
        if not keep:continue
        ix={s:i for i,s in enumerate(ss)}; h=len(ss); T=np.zeros((h,h),complex)
        d=np.array([sum(en[x,2*(s>>x&1)+(s>>(n+x)&1)] for x in range(n))-shift for s in ss])
        for x,y,tu,td in edges:
            for off,c in [(0,tu),(n,td)]:
                for i,j,v in [(x+off,y+off,c),(y+off,x+off,np.conj(c))]:
                    for col,s in enumerate(ss):
                        if not(s>>j&1) or s>>i&1:continue
                        b=s^(1<<j);sgn=(-1)**((s&((1<<j)-1)).bit_count()+(b&((1<<i)-1)).bit_count());T[ix[b|(1<<i)],col]+=v*sgn
        if M is None:
            X=expm(np.kron(np.eye(k+1),np.diag(-beta*d))+np.kron(np.diag(np.ones(k),1),-beta*T))
            a += [np.diag(X[:h,j*h:(j+1)*h])[keep].sum() for j in range(k+1)]
        else:
            dt=beta/M; D=np.exp(-dt*d/2); q=[np.eye(h,dtype=complex)]
            for j in range(1,k+1):q.append(q[-1]@(-dt*T)/j)
            q=[D[:,None]*A*D[None,:] for A in q];p=[np.eye(h,dtype=complex)]+[np.zeros((h,h),complex) for _ in range(k)]
            m=M
            while m:
                if m&1:p=mul(p,q,k)
                m//=2
                if m:q=mul(q,q,k)
            a += [np.diag(A)[keep].sum() for A in p]
    if not a[0].real>0:raise FloatingPointError('atomic trace underflow; use certified multiprecision')
    b=log_series(a)
    if np.max(abs(b.imag))>1e-7:raise FloatingPointError('large imaginary residual')
    return b.real


def log_partition(onsite,edges,beta,eps=.1,M=None,pins=None,even_torus=False):
    """Return (approximate log Z, analytic log truncation error, m).
    eps is the intended relative error budget; roundoff not certified here.
    M=None gives exact-Hamiltonian counting rather than a Trotter trace.
    """
    onsite=np.asarray(onsite,float);edges=list(edges);n=len(onsite);pins={} if pins is None else dict(pins)
    if not n or beta<0 or not 0<eps<=1 or (M is not None and (not isinstance(M,int) or M<1)):raise ValueError('invalid inputs')
    if any(x not in range(n) or a not in range(4) for x,a in pins.items()):raise ValueError('invalid pin')
    deg=np.zeros(n,int);seen=set()
    for x,y,*_ in edges:
        if x==y or x not in range(n) or y not in range(n) or tuple(sorted((x,y))) in seen:raise ValueError('simple graph required')
        deg[x]+=1;deg[y]+=1;seen.add(tuple(sorted((x,y))))
    if max(deg)>6:raise ValueError('degree exceeds six')
    en=atomic_energies(onsite);l0=logsumexp(-beta*en,axis=1);logZ0=float(sum(-beta*en[x,pins[x]] if x in pins else l0[x] for x in range(n)))
    r=beta*max((abs(tu)+abs(td) for x,y,tu,td in edges),default=0.)
    if r==0:return logZ0,0.,1
    rstar=(.875 if even_torus else .7)/(6*exp(.25));pstar=exp(float(np.min(-beta*en-l0[:,None]))) if pins else 1.
    rho=r/(rstar*pstar)
    if not rho<1:raise ValueError('outside the certified convergence domain')
    m=max(1,ceil(log(n/eps)/log(1/rho)));k=m-1
    cache={frozenset():np.zeros(k+1)}
    def local(A):
        A=frozenset(A)
        if A not in cache:
            vs=sorted({x for i in A for x in edges[i][:2]}); ix={x:j for j,x in enumerate(vs)}
            cache[A]=local_series(onsite[vs],[(ix[x],ix[y],tu,td) for x,y,tu,td in (edges[i] for i in A)],beta,k,M,{ix[x]:p for x,p in pins.items() if x in ix})
        return cache[A]
    b=np.zeros(k+1)
    for S in supports(edges,k):
        ss=sorted(S)
        for j in range(len(ss)+1):
            for A in combinations(ss,j):b+=(-1)**(len(ss)-j)*local(A)
    return logZ0+float(sum(b)),n/4*rho**m,m


def sample_occupations(onsite,edges,beta,eps=.1,M=None,even_torus=False,rng=None):
    """Sequential approximate Gibbs occupation sample; not an HS-field sampler."""
    n=len(onsite);rng=np.random.default_rng() if rng is None else rng;pins={}
    for x in range(n):
        vals=np.array([log_partition(onsite,edges,beta,eps/(4*n),M,{**pins,x:a},even_torus)[0] for a in range(4)])
        pins[x]=int(rng.choice(4,p=np.exp(vals-logsumexp(vals))))
    return [pins[x] for x in range(n)]

if __name__=='__main__':
    import json
    onsite=[(1.,.2,-.11),(.8,-.1,.02),(1.3,.12,.04),(.5,-.03,.07)]
    edges=[(i,(i+1)%4,.003*np.exp(1j*p),.003*np.exp(1j*(.37*p-.22))) for i,p in enumerate([.31,-.72,.53,np.pi+.22])]
    # Local-support computation versus full-support coefficient calculation.
    ans=log_partition(onsite,edges,.8,eps=1e-5,M=None,even_torus=True)
    k=ans[2]-1;ref=float(sum(logsumexp(-.8*atomic_energies(onsite),axis=1))+sum(local_series(onsite,edges,.8,k,None,{})))
    assert abs(ans[0]-ref)<1e-11
    # Pinned finite-slice count and a genuine sequential sample.
    pin=log_partition(onsite,edges,.8,eps=.02,M=3,pins={0:1},even_torus=True)
    sample=sample_occupations(onsite,edges,.8,eps=.1,M=3,even_torus=True,rng=np.random.default_rng(20261124))
    print(json.dumps({'log_count':ans,'full_support_same_order_error':abs(ans[0]-ref),'pinned_M3':pin,'sample':sample},indent=2))
