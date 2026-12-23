"""R07 reproducible exact-arithmetic checks and floating-point cross-checks.
Run from archive root. No external solver or network needed."""
from fractions import Fraction as F
from math import isqrt, log, ceil, sqrt, atanh, pi, erfc, lcm
from pathlib import Path
import json, platform, itertools, time
import numpy as np
import scipy
from scipy.linalg import eigh, expm
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
start=time.time(); rng=np.random.default_rng(721612)
root=Path(__file__).resolve().parents[1]; data=root/'data'; figures=root/'figures'

def frontier(m):
    # g(k) = a_k v + b_k; exact recurrence and terminal boundary.
    coeff=[(F(0),F(0)),(F(5,12),-F(1,4))]
    for k in range(2,m):
        a,b=coeff[-1]; ap,bp=coeff[-2]; z=isqrt(4*k)
        boundary=2*(z+(z*z!=4*k)); rate=F(3,5)*boundary
        coeff.append((a+(1+F(9,5)*k*a-k*ap)/rate,b+(-F(4,5)*k+F(9,5)*k*b-k*bp)/rate))
    a,b=coeff[-1];ap,bp=coeff[-2]
    v=(F(4,5)*m-F(9,5)*m*b+m*bp)/(1+F(9,5)*m*a-m*ap)
    g=[a*v+b for a,b in coeff]; assert g[0]==0 and all(x<=y for x,y in zip(g,g[1:])) and g[-1]<1
    assert F(3,5)+F(12,5)*g[1]==v
    for k in range(2,m+1):
        z=isqrt(4*k); bd=2*(z+(z*z!=4*k)); nxt=g[min(k,m-1)]
        assert F(4,5)*k*(1-g[k-1])-k*(g[k-1]-g[k-2])+F(3,5)*bd*(nxt-g[k-1])==v
    assert F(4,5)*(m+1)*(1-g[-1])>=v
    return v,g
vs=[frontier(m) for m in range(2,13)]; v,g=vs[-1]
assert v>F(126996,100000)
log5lb=2*sum((F(2,3)**(2*j+1)/F(2*j+1) for j in range(20)),F(0)); assert F(27,5)/log5lb<F(33553,10000)
# exact duality, harmonic function and detailed balance
n_dual=n_harm=n_bal=0
for n,edges in [(4,[(0,1),(1,2),(2,3),(3,0)]),(8,[(i,i^(1<<k)) for i in range(8) for k in range(3) if i<i^(1<<k)])]:
    for i,j in edges:
        a,b=1<<i,1<<j; e=a|b
        for B in (a,b,e):
            forward=[(s&~e)|(B if s&e else 0) for s in range(1<<n)]
            backward=[(s&~e)|(e if s&B else 0) for s in range(1<<n)]
            for s,fwd in enumerate(forward):
                for t,bwd in enumerate(backward):
                    assert bool(fwd&t)==bool(s&bwd); n_dual+=1
        for s in range(1<<n):
            phi=lambda u: F(1,4**u.bit_count())
            assert 5*phi(s)==sum(w*phi((s&~e)|(e if s&B else 0)) for B,w in [(a,1),(b,1),(e,3)]);n_harm+=1
            if s&e:
                for t,w in [((s&~e)|a,1),((s&~e)|b,1),((s&~e)|e,3)]:
                    assert 3**s.bit_count()*w==3**t.bit_count()*3**((s&e).bit_count()-1);n_bal+=1
# Verify pair drift and corrected frontier on a box, all outward incident edges included.
pts=list(itertools.product(range(3),range(2),range(2))); pset=set(pts)
dirs=[(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)]
def neighbors(x):return [tuple(a+b for a,b in zip(x,d)) for d in dirs]
nb={x:neighbors(x) for x in pset|{y for x in pts for y in neighbors(x)}}
weights={x:5**(x[0]+1) for x in nb}; den=lcm(*(z.denominator for z in g),v.denominator)
g_int=[int(z*den) for z in g]; v_int=int(v*den)
def vals(S):
    M=sum(weights[x] for x in S); P=sum(weights[x]*sum(y in S for y in nb[x]) for x in S)
    R=max(x[0] for x in S); k=sum(x[0]==R for x in S); G=R*den+g_int[min(k,len(g))-1]
    return M,P,G
n_config=n_transition=0; min_slack=None
for mask in range(1,1<<len(pts)):
    S={x for i,x in enumerate(pts) if mask>>i&1}; M,P,G=vals(S); dm=dp=dg=0
    es={tuple(sorted((x,y))) for x in S for y in nb[x]}
    for a,b in es:
        base=S-{a,b}
        for B,w in [({a},1),({b},1),({a,b},3)]:
            m,p,gg=vals(base|B);dm+=w*(m-M);dp+=w*(p-P);dg+=w*(gg-G);n_transition+=1
    # dM/5=(154/25)M-(4/5)P; dP/5 >= (228/25)M-(18/5)P
    assert 5*dm==154*M-20*P
    assert 5*dp>=228*M-90*P
    assert 12*dm-dp<=27*(12*M-P)  # multiply F drift by 60
    assert dg>=5*v_int
    slack=F(dg,5*den)-v; min_slack=slack if min_slack is None else min(min_slack,slack)
    n_config+=1
# Gaussian exact spectral filter vs Gauss-Hermite quadrature; finite-time rank deletion.
num=[]; rank=[]; raw={}
from numpy.polynomial.hermite import hermgauss
nodes,wh=hermgauss(96)
for trial in range(24):
    d=8; E=np.sort(rng.uniform(-1,1,d)); E[1]=E[0] # exact degeneracy
    Z=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)); A=(Z+Z.conj().T)/2; A/=np.linalg.norm(A,2); A-=np.trace(A).real/d*np.eye(d)
    diff=E[:,None]-E[None,:]; T=.2+.8*rng.random(); block=A*(diff==0); filt=A*np.exp(-.5*T*T*diff**2)
    quad=np.zeros_like(A)
    for x,w in zip(nodes,wh):quad+=w/np.sqrt(np.pi)*A*np.exp(1j*np.sqrt(2)*T*x*diff)
    err=float(np.linalg.norm(filt-block,2)); bd=float(np.linalg.norm(A,'fro')*np.exp(-.5*T*T*np.min(abs(diff[diff!=0]))**2)); pos=float(np.trace(A@filt).real/d-np.linalg.norm(block,'fro')**2/d)
    assert err<=bd+1e-12 and pos>=-1e-12
    raw[f"gaussian_{trial}_E"]=E.copy(); raw[f"gaussian_{trial}_A"]=A.copy(); raw[f"gaussian_{trial}_filter"]=filt.copy(); raw[f"gaussian_{trial}_quadrature"]=quad.copy(); raw[f"gaussian_{trial}_block"]=block.copy()
    num.append(dict(trial=trial,T=float(T),quadrature_residual=float(np.linalg.norm(quad-filt,2)),error=err,bound=bd,positive_margin=pos))
    r=1+trial%3; U=np.diag(np.exp(-1j*E*T)); ops=[]
    for _ in range(4):
        z=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)); z/=np.linalg.norm(z,2); ops.append(U.conj().T@z@U)
    full=np.eye(d,dtype=complex); sub=np.eye(d-r,dtype=complex)
    for z in ops:full=full@z;sub=sub@z[r:,r:]
    error=abs(np.trace(full)/d-np.trace(sub)/(d-r)); sfferr=abs(abs(np.trace(U)/d)**2-abs(np.trace(U[r:,r:])/(d-r))**2)
    assert error<=(len(ops)+1)*r/d+1e-12 and sfferr<=4*r/d+1e-12
    raw[f"rare_{trial}_ops"]=np.array(ops); raw[f"rare_{trial}_full"]=full; raw[f"rare_{trial}_compressed"]=sub; raw[f"rare_{trial}_U"]=U
    rank.append(dict(trial=trial,trace_error=float(error),sff_error=float(sfferr),rank=r))
# Construct and check interacting (not quadratic) finite-spin dynamics.
I=np.eye(2); Z=np.diag([1.,-1.]); ann=np.array([[0.,1.],[0.,0.]])
def kronlist(L):
    x=np.ones((1,1))
    for a in L:x=np.kron(x,a)
    return x
inter=[]; n=5; d=2**n; cs=[kronlist([Z if i<j else ann if i==j else I for i in range(n)]) for j in range(n)]
for trial in range(12):
    h=np.diag(rng.uniform(-20,20,n))+np.diag(np.ones(n-1),1)+np.diag(np.ones(n-1),-1); en,V=eigh(h); modes=[sum(V[j,a]*cs[j] for j in range(n)) for a in range(n)]; Ns=[c.T@c for c in modes]; H=sum(en[a]*Ns[a] for a in range(n)); bars=[sum(V[j,a]**2*Ns[a] for a in range(n)) for j in range(n)]; G=sum(bars[j]@bars[j+1] for j in range(n-1)); g0=.7; A=cs[0]+cs[0].T; t=.1+.1*trial
    U=expm(-1j*t*(H+g0*G)); U0=expm(-1j*t*H); Ug=expm(-1j*t*g0*G); comm=max(np.linalg.norm(H@b-b@H,2) for b in bars); pair=max(np.linalg.norm(a@b-b@a,2) for a in bars for b in bars); factor=float(np.linalg.norm(U-U0@Ug,2));
    quartic=max(sum(V[j,a]**2*V[j+1,b]**2+V[j,b]**2*V[j+1,a]**2 for j in range(n-1)) for a in range(n) for b in range(a+1,n)); assert quartic>0
    # Compare interaction diagonal in Fock eigenmodes via vacuum and all pairs.
    vac=np.eye(d)[:,0]; verr=0.
    for a in range(n):
        for b in range(a+1,n):
            ab=modes[a].T@modes[b].T@vac; aa=modes[a].T@vac; bb=modes[b].T@vac
            cross=ab@G@ab-aa@G@aa-bb@G@bb+vac@G@vac
            target=sum(V[j,a]**2*V[j+1,b]**2+V[j,b]**2*V[j+1,a]**2 for j in range(n-1))
            verr=max(verr,abs(cross-target))
    assert max(comm,pair,factor,verr)<1e-11
    raw[f"interacting_{trial}_h"]=h; raw[f"interacting_{trial}_eigenvalues"]=en; raw[f"interacting_{trial}_modes"]=V; raw[f"interacting_{trial}_H0"]=H; raw[f"interacting_{trial}_V"]=G; raw[f"interacting_{trial}_densities"]=np.array(bars); raw[f"interacting_{trial}_U"]=U; raw[f"interacting_{trial}_U0"]=U0; raw[f"interacting_{trial}_Ug"]=Ug
    inter.append(dict(trial=trial,conservation=float(comm),density_commutator=float(pair),factorization=factor,quartic_max=float(quartic),quartic_residual=float(verr)))
# Explicit gap is stored in log form to avoid underflow.
gaps=[]
for beta in [.1,.25,.5,.75,.9]:
    a=beta/4; R=.5; Rprime=(R+2*a)/2; r=min(a/4,(Rprime-2*a)/3); kappa=pi/(4*a); eta=.5; b=atanh(1-eta); N=ceil(2*(b/kappa+2*a)/r); B=(1+(1-Rprime/R)**-2)*np.exp(2*b+2*kappa*r)
    gaps.append(dict(beta=beta,eta=eta,N=N,logB=float(log(B)),log10_inverse_deficit=float(2**N*log(B)/log(10))))
out=dict(environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,platform=platform.platform()),exact=dict(duality=n_dual,harmonic=n_harm,detailed_balance=n_bal,configurations=n_config,transitions=n_transition,min_frontier_slack=str(min_slack),frontier=[dict(m=m,v=str(v0),v_float=float(v0),g=[str(a) for a in g0]) for m,(v0,g0) in enumerate(vs,2)],upper=float(F(27,5))/log(5),log5_lower=str(log5lb)),gaussian=num,rare=rank,interacting=inter,thermal_gap=gaps,wall_seconds=time.time()-start)
np.savez_compressed(data/'r07_raw_matrices.npz',**raw)
(data/'r07_results.json').write_text(json.dumps(out,indent=2)+'\n')
fig,ax=plt.subplots(figsize=(7.2,3.8));ax.plot(range(2,13),[float(z[0]) for z in vs],'o-',label='R07 exact rational lower certificates');ax.axhline(float(F(27,5))/log(5),ls='--',label='R07 pair-weight upper bound');ax.axhline(1,ls=':',label='R05 lower bound');ax.set(xlabel='Frontier cutoff m',ylabel='Directional speed / edge rate',ylim=(.85,3.6));ax.legend(fontsize=8);ax.grid(alpha=.2);fig.tight_layout();fig.savefig(figures/'r07_speed.pdf');plt.close(fig)
print(json.dumps(dict(exact=out['exact']|{'frontier':[dict(m=m,v=float(z[0])) for m,z in enumerate(vs,2)]},gaussian_max=max(x['quadrature_residual'] for x in num),interaction_max=max(max(x[k] for k in ['conservation','density_commutator','factorization','quartic_residual']) for x in inter),wall_seconds=out['wall_seconds']),indent=2))
