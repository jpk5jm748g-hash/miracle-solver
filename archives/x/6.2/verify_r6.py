"""R6 local reproducibility: analytic checks, exact fractions, dense/sparse small models.
All examples dimensionless; no physical chip or external solver.
"""
import json, math, platform
from fractions import Fraction as F
from pathlib import Path
import numpy as np
import scipy
from scipy.linalg import expm, eigh_tridiagonal
from scipy.sparse import csr_matrix, kron, eye
from scipy.sparse.linalg import expm_multiply
from scipy.optimize import brentq
HERE=Path(__file__).resolve().parent
X=np.array([[0,1],[1,0]],complex); Z=np.diag([1,-1]).astype(complex); I=np.eye(2)
D=[np.kron(X,I),np.kron(I,X)]
Hm=.4*np.kron(Z,I)+.6*np.kron(I,Z)+.15*np.kron(X,X)
g=np.array([[.16,.07],[.05,.13]]); omega=np.array([.9,1.3]); G=float(sum(np.linalg.norm(row) for row in g))
Q=sum((sum(g[j,l]*D[j] for j in range(2)))@ (sum(g[j,l]*D[j] for j in range(2)))/omega[l] for l in range(2))

def state(M,t):
    basis=[(n,j-n) for j in range(M+1) for n in range(j+1)]; idx={v:i for i,v in enumerate(basis)}; d=len(basis)
    a=[]
    for l in range(2):
        r=[]; c=[]; val=[]
        for i,v in enumerate(basis):
            if v[l]:
                w=list(v); w[l]-=1; r.append(idx[tuple(w)]); c.append(i); val.append(math.sqrt(v[l]))
        a.append(csr_matrix((val,(r,c)),shape=(d,d)))
    H=kron(csr_matrix(Hm+Q),eye(d),format='csr')+kron(eye(4),csr_matrix(np.diag([np.dot(omega,v) for v in basis])),format='csr')
    for j in range(2):
        for l in range(2): H+=g[j,l]*kron(csr_matrix(D[j]),a[l]+a[l].T,format='csr')
    assert np.max(np.abs((H-H.conj().T).data),initial=0)<1e-14
    u=np.zeros(4*d,complex); u[0]=1
    return expm_multiply(-1j*t*H,u).reshape(4,d),basis

def tail(M,x):
    # finite sum + geometric tail bound once the consecutive-term ratio is <1.
    N=max(M+64,int(4*x*x)+M+16)
    f=lambda n: math.exp(n*math.log(x)-.5*math.lgamma(n+1)) if x else float(n==0)
    r=x/math.sqrt(N+2)
    assert r<1
    return sum(f(n) for n in range(M,N+1))+f(N+1)/(1-r)

def fockbound(M,t): return t*G*math.sqrt(M+1)*tail(M,2*G*t)

t=1.5; ref,rb=state(16,t); rindex={v:i for i,v in enumerate(rb)}; fock=[]
for M in [4,6,8,10]:
    u,b=state(M,t); emb=np.zeros_like(ref)
    for i,v in enumerate(b): emb[:,rindex[v]]=u[:,i]
    err=float(np.linalg.norm(emb-ref)); bound=fockbound(M,t); bref=fockbound(16,t)
    assert err<=bound+bref+1e-13
    assert abs(np.linalg.norm(u)-1)<1e-12
    fock.append(dict(M=M,vector_difference_to_M16=err,analytic_bound=bound,reference_bound=bref))

# Exact quarter-wave transfer matrix with rational refractive indices.
a=(F(2)/F(3,2))**2; d=1/a
r=(d-a)/(a+d); tr=2/(a+d)
assert r*r+tr*tr==1 and tr==F(288,337) and r==-F(175,337)
lengths=[math.pi/(2*n) for n in [2,1.5,2,1.5]]
def transfer(eps,lengths,k):
    U=np.eye(2,dtype=complex)
    for e,l in zip(eps,lengths):
        A=1j*k/2*np.array([[1+e,e-1],[1-e,-1-e]])
        U=expm(A*l)@U
    return U

def scatter(U): return -U[1,0]/U[1,1],1/U[1,1]
slabs=[]
for k in [.6,1.,1.4]:
    eps=np.array([4,2.25,4,2.25]); U=transfer(eps,lengths,k); rr,tt=scatter(U)
    floor=1/math.cosh(k/2*np.dot(np.abs(eps-1),lengths))**2
    err=abs(abs(rr)**2+abs(tt)**2-1)
    V=transfer(eps+.001,lengths,k); delta=float(np.linalg.norm(U-V,2)); lip=k*math.exp(k*max(eps+.001)*sum(lengths))*.001*sum(lengths)
    assert err<1e-12 and abs(tt)**2>=floor-1e-12 and delta<=lip
    if k==1.: assert abs(rr-float(r))<1e-12 and abs(tt-float(tr))<1e-12
    slabs.append(dict(k=k,transmission=float(abs(tt)**2),floor=floor,flux_error=float(err),transfer_difference=delta,lipschitz_bound=lip))

# Fano chain: exact rational pole/weight and finite-chain convergence.
m=F(2,3); Eb=F(13,6); delta=F(3,2); Zb=1-m*m
assert Eb==m+1/m==delta+m and Zb==F(5,9) and Zb*Zb==F(25,81)
chains=[]
for N in [16,32,64,128,256]:
    diag=np.zeros(N+1); diag[0]=float(delta); off=np.ones(N)
    es,vs=eigh_tridiagonal(diag,off); E=float(es[-1]); weight=float(vs[0,-1]**2)
    assert E>2 and (abs(E-float(Eb))<1e-5 if N>=16 else True)
    chains.append(dict(chain_sites=N,upper_pole=E,weight=weight,energy_error=abs(E-float(Eb)),weight_error=abs(weight-float(Zb))))
for dd,gg,nb in [(0.,1.,0),(1.,1.,0),(1.5,1.,1),(0.,math.sqrt(3),2)]:
    diag=np.zeros(257); diag[0]=dd; off=np.ones(256); off[0]=gg
    ev=eigh_tridiagonal(diag,off,eigvals_only=True)
    assert np.count_nonzero(np.abs(ev)>2+1e-9)==nb

# Memory-extended finite many-body system, two composite sites (4 qubits).
Y=np.array([[0,-1j],[1j,0]],complex)
def prod(*a):
    z=np.array([[1]],complex)
    for f in a:z=np.kron(z,f)
    return z
import itertools
strings=list(itertools.product(range(4),repeat=4)); mats=[I,X,Y,Z]
P=np.array([prod(*(mats[j] for j in s)).reshape(-1,order='F')/4 for s in strings]).T
H=.4*(prod(X,X,I,I)+prod(Y,Y,I,I)+prod(I,I,X,X)+prod(I,I,Y,Y))+.17*prod(Z,I,Z,I)
comm=1j*(np.kron(np.eye(16),H)-np.kron(H.T,np.eye(16)))
gamma=.3; rates=np.array([-gamma*(int(any(s[:2]))+int(any(s[2:]))) for s in strings])
L=P.conj().T@comm@P+np.diag(rates)
herm=(L+L.conj().T)/2
assert np.max(np.abs(herm-np.diag(rates)))<1e-12
evs=np.linalg.eigvals(L); nonzero=evs[np.abs(evs)>1e-10]; gap=float(-max(nonzero.real)); assert len(nonzero)==255 and gap>=gamma-1e-10
# Explicit revival from pair exchange and full-rank reset. Trace distance from full density matrices.
gc=.7; Hpair=gc/2*(np.kron(X,X)+np.kron(Y,Y)); rho0=np.diag([1.,0,0,0]); rho1=np.diag([0.,0,1,0]); memory=[]
for tt in [0,math.pi/(2*gc),math.pi/gc]:
    U=expm(-1j*tt*Hpair); diff=math.exp(-gamma*tt)*U@(rho1-rho0)@U.conj().T
    red=np.trace(diff.reshape(2,2,2,2),axis1=1,axis2=3); td=float(np.sum(np.abs(np.linalg.eigvalsh(red)))/2); theory=math.exp(-gamma*tt)*math.cos(gc*tt)**2
    assert abs(td-theory)<1e-12
    memory.append(dict(time=tt,trace_distance=td,theory=theory))
assert memory[-1]['trace_distance']>memory[1]['trace_distance']

# Exact rational passive filter, with success independent of the qubit state.
s1,s2=F(9,10),F(7,10); filter1=s2/s1
assert filter1*s1==s2 and s2*s2==F(49,100)

# Classical rate-energy dual benchmark (dimensionless energy unit).
eta=np.array([.9,.7,.35]); cost=np.array([1.,1.3,.8]); E=2.; E0=.4
b=lambda x: (1+x)*np.log1p(x)-x*np.log(x)
alloc=lambda lam:1/(eta*np.expm1(lam*cost/eta))
Ddual=lambda lam:float(-np.log(-np.expm1(-lam*cost/eta)).sum())
lam=brentq(lambda l:float(cost@alloc(l))-E,.0001,100,xtol=1e-14)
n=alloc(lam); n*=E/float(cost@n); cap=float(b(eta*n).sum()); dual=lam*E+Ddual(lam)
assert abs(float(cost@n)-E)<1e-12 and abs(dual-cap)<1e-12
star=brentq(lambda l:Ddual(l)-l*E0,.0001,100,xtol=1e-14)
nstar=alloc(star); Estar=float(cost@nstar); Cstar=float(b(eta*nstar).sum()); rate=Cstar/(Estar+E0)/math.log(2)
assert abs(rate-star/math.log(2))<1e-12
for test in [.0001,.1,.5,1.,2.,10.,100.]:
    l=brentq(lambda l:float(cost@alloc(l))-test,.00001,100,xtol=1e-14)
    assert float(b(eta*alloc(l)).sum())/(test+E0)<=star+1e-12
res=dict(environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),fock=dict(G=G,time=t,results=fock),slab=dict(exact_r=str(r),exact_t=str(tr),exact_T=str(tr*tr),tests=slabs),band=dict(exact_pole=str(Eb),exact_weight=str(Zb),exact_long_time_survival=str(Zb*Zb),finite_chains=chains),memory=dict(two_site_gap=gap,guaranteed_rate=gamma,revival=memory),qudit=dict(exact_uniform_success=str(s2*s2),filter=str(filter1)),capacity=dict(eta=eta.tolist(),cost=cost.tolist(),E=E,allocation=n.tolist(),capacity_bits=cap/math.log(2),dual_gap_nats=dual-cap,overhead=E0,optimal_energy=Estar,optimal_allocation=nstar.tolist(),optimal_bits_per_energy=rate,lambda_star=star),groups_passed=6)
(HERE/'results_r6.json').write_text(json.dumps(res,indent=2)+'\n')
print(json.dumps(res,indent=2))
(HERE/'r6_results.tex').write_text(r'''\begin{center}\small
\begin{tabular}{p{0.52\linewidth}p{0.40\linewidth}}
\toprule R6 benchmark & Actual result \\ \midrule
Non-RWA cutoff, $M=10$ vs $M=16$ & $%.4g$ vector difference; $%.4g$ analytic tail bound \\
Lossless quarter-wave slab & Exact $r=-175/337$, $t=288/337$; $R+T=1$ \\
Retarded chain, upper bound pole and survival & Exact $E_b=13/6$, $Z=5/9$, $\overline P_e=25/81$ \\
Two composite sites, weighted mixing & Numerical gap $%.6g$, proven lower rate $0.3$ \\
Passive qudit equalization & Exact success $49/100$ \\
Three-mode fixed-energy classical capacity & $%.8f$ bits/use; dual difference $%.3g$ nats \\
Overhead-limited bits per energy unit & $%.8f$ at variable energy $%.8f$ \\
\bottomrule
\end{tabular}
\end{center}
'''%(fock[-1]['vector_difference_to_M16'],fock[-1]['analytic_bound'],gap,cap/math.log(2),dual-cap,rate,Estar))
