#!/usr/bin/env python3
"""R07 reproducibility: geodesic-jump coefficient, exact receiver channel,
finite Krylov certificate and gauge-breaking leakage. Deterministic tests.
"""
import json
from math import comb, factorial
from pathlib import Path
import numpy as np
from scipy.linalg import expm
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parent.parent
RES=ROOT/'results'; FIG=ROOT/'figures'; RES.mkdir(exist_ok=True);FIG.mkdir(exist_ok=True)
rng=np.random.default_rng(20261117)
checks=0; maxerr=0.0

def ck(cond, note='condition'):
    global checks
    checks+=1
    if not cond: raise AssertionError(note)

def near(a,b,tol=1e-10,note='equality'):
    global maxerr
    err=float(np.max(np.abs(np.asarray(a)-np.asarray(b))))
    maxerr=max(maxerr,err); ck(err<=tol,note+f' err={err}')

def ring(M,J=1,eps=None):
    n=2*M
    h=np.zeros((n,n),complex)
    for k in range(n-1):h[k,k+1]=h[k+1,k]=J
    h[0,-1]=h[-1,0]=-J
    if eps is not None: h+=np.diag(eps)
    return h

def liou(A,h,gamma):
    out=-1j*(h@A-A@h)
    diag=np.diag_indices(h.shape[0]); out-=0.5*(gamma[:,None]+gamma[None,:])*A
    out[diag]+=gamma*A[diag]
    return out

def pcoeff(h,gamma,x,y,n):
    R=np.zeros_like(h);R[x,x]=1
    for k in range(n):R=liou(R,h,gamma)
    return float(R[y,y].real/factorial(n))

def predicted(h,gamma,x,y,d):
    n=h.shape[0]; A=(np.abs(h)>1e-10); np.fill_diagonal(A,False)
    # independently compute distance-to-y by BFS
    def bfs(s):
        D=np.full(n,9999,int);D[s]=0;q=[s]
        for u in q:
            for v in np.flatnonzero(A[u]):
                if D[v]==9999:D[v]=D[u]+1;q.append(int(v))
        return D
    dx=bfs(x);dy=bfs(y)
    powers={0:np.eye(n,dtype=complex)}
    for k in range(1,d+1):powers[k]=powers[k-1]@h
    val=0.
    weights=[]
    for z in range(n):
        a=int(dx[z]);b=int(dy[z]);
        if a+b!=d:continue
        P=powers[a][z,x]*powers[b][y,z]
        w=comb(2*a,a)*comb(2*b,b)*abs(P)**2/factorial(2*d+1)
        val+=float(gamma[z]*w)
        weights.append((z,float(w)))
    return val,weights

def density(h,gamma,x,t):
    n=h.shape[0]; I=np.eye(n,dtype=complex)
    # column-major vectorization for commutator and dephasing
    L=-1j*(np.kron(I,h)-np.kron(h.T,I))
    for a in range(n):
        P=np.diag(I[a]);L+=gamma[a]*(np.kron(P,P)-0.5*np.kron(I,P)-0.5*np.kron(P,I))
    R=np.zeros((n,n),complex);R[x,x]=1
    return (expm(L*t)@R.flatten('F')).reshape((n,n),order='F')

def channeleigs(p,f):
    # basis |input,output> = |00>, |01>, |10>, |11>
    C=np.zeros((4,4),complex)
    C[0,0]=.5;C[2,2]=(1-p)/2;C[3,3]=p/2
    C[0,3]=np.conj(f)/2;C[3,0]=f/2
    Cpt=C.reshape(2,2,2,2).transpose(0,3,2,1).reshape(4,4)
    return np.linalg.eigvalsh(C),np.linalg.eigvalsh(Cpt)

# exact analytic combinatorics: reproduce R03 in its entire family
for M in range(2,17):
    lhs=sum(comb(2*a,a)*comb(2*(M-a),M-a) for a in range(1,M))
    near(lhs,4**M-2*comb(2*M,M),1e-8,'Vandermonde exact')
    ww=[comb(2*a,a)*comb(2*(M-a),M-a) for a in range(1,M)]
    ck(max(ww)==ww[0]==ww[-1],'optimal geodesic noise vertex')

# random onsite energies/rates do not affect leading coefficient except via gamma
for M in (2,3,4,5):
    for rep in range(25):
        eps=rng.normal(scale=.7,size=2*M)
        gam=rng.uniform(.05,1.7,size=2*M)
        h=ring(M,J=float(rng.uniform(.3,1.3)),eps=eps)
        d=M;P=np.linalg.matrix_power(h,d)
        near(P[M,0],0,2e-11,'geodesic destructive interference')
        target,weights=predicted(h,gam,0,M,d)
        for n in range(2*d+1):
            if n in (0,1,2*d-1,2*d):near(pcoeff(h,gam,0,M,n),0,5e-9,'early Taylor vanishes')
        near(pcoeff(h,gam,0,M,2*d+1),target,3e-8,'geodesic activation coefficient')

# nonuniform edge weights along the two arms, with products cancelling at shortest order
for rep in range(20):
    M=3; n=2*M
    h=ring(M,1)
    ws=rng.uniform(.6,1.6,size=n)
    ws[-1]=np.prod(ws[:M])/np.prod(ws[M:-1])
    for e in range(n-1): h[e,e+1]=h[e+1,e]=ws[e]
    h[0,-1]=h[-1,0]=-ws[-1]
    h+=np.diag(rng.normal(size=n))
    gamma=rng.uniform(.1,1.5,size=n)
    near(np.linalg.matrix_power(h,M)[M,0],0,2e-10,'weighted flux cancellation')
    target,_=predicted(h,gamma,0,M,M)
    near(pcoeff(h,gamma,0,M,2*M+1),target,1e-8,'weighted graph coefficient')

# full quantum channel Choi and PPT classification, with dephasing symmetry
summary=[]
for M in (2,3,4):
    n=2*M;h=ring(M)
    for rep in range(15):
        gam=rng.uniform(.1,1.8,size=n)
        eps=rng.normal(scale=.3,size=n)
        for z in range(1,M):gam[n-z]=gam[z];eps[n-z]=eps[z]
        h=ring(M,eps=eps)
        K=h-0.5j*np.diag(gam)
        for t in (.17,.58,1.25):
            f=expm(-1j*K*t)[M,0]
            near(f,0,2e-12,'mirror-protected vacuum coherence')
            p=float(density(h,gam,0,t)[M,M].real)
            ck(p>0,'positive activation')
            ev,ept=channeleigs(p,f)
            ck(np.min(ev)>=-1e-12 and np.min(ept)>=-1e-12,'PPT dark channel')
        summary.append(dict(M=M,trial=rep,p=p,f_abs=float(abs(f))))

# symmetry-breaking leakage exact first nonzero K^{M+1} coefficient
for M in (2,3,4,5):
    h=ring(M)
    for rep in range(30):
        gam=rng.uniform(.05,2,size=2*M)
        K=h-0.5j*np.diag(gam)
        # upper arm 0,1,...,M; lower arm 0,2M-1,...,M
        Delta=sum(gam[z] for z in range(1,M))-sum(gam[z] for z in range(M+1,2*M))
        pred=-.5j*Delta # J=1
        near(np.linalg.matrix_power(K,M)[M,0],0,3e-10,'no shortest coherent walk')
        near(np.linalg.matrix_power(K,M+1)[M,0],pred,2e-8,'Krylov symmetry-leakage coefficient')
        t=.35
        f=expm(-1j*K*t)[M,0]
        p=float(density(h,gam,0,t)[M,M].real)
        ck(p+2e-12>=abs(f)**2,'CPTP receiver positivity')
        ev,ept=channeleigs(p,f)
        ck(np.min(ev)>=-2e-12,'Choi positive')
        predicted_neg=(1-p-np.sqrt((1-p)**2+4*abs(f)**2))/4
        near(min(ept),predicted_neg,1e-12,'Choi PPT eigenvalue')
        if abs(f)>1e-8:ck(min(ept)<0,'non-EB if nonzero coherence')

# finite-Krylov: exactly dark iff N initial moments vanish
for M in (2,3,4):
    h=ring(M);n=2*M
    gam=np.ones(n)*.5;K=h-0.5j*np.diag(gam)
    for k in range(n):near(np.linalg.matrix_power(K,k)[M,0],0,1e-12,'finite Krylov dark')
    gam[1]=.7;K=h-0.5j*np.diag(gam)
    ck(any(abs(np.linalg.matrix_power(K,k)[M,0])>1e-9 for k in range(n)),'Krylov converse broken symmetry')

# explicit N=4 exact positive coefficient and plots
M=2;h=ring(M);times=np.linspace(0,3,151)
fig,ax=plt.subplots(figsize=(7.1,3.65))
for gamma,label in ((np.zeros(4),'coherent, no noise'),(np.ones(4)*.4,'symmetric $\\gamma=0.4$'),(np.ones(4)*1.2,'symmetric $\\gamma=1.2$')):
    P=[float(density(h,gamma,0,t)[M,M].real) for t in times]
    ax.plot(times,P,label=label,linewidth=1.8)
ax.set(xlabel='time ($J=1$)',ylabel='antipodal occupation probability',title='Exact R07 dephasing-activated dark-port population')
ax.grid(alpha=.22);ax.legend(fontsize=8);fig.tight_layout()
fig.savefig(FIG/'r07_population.pdf');fig.savefig(FIG/'r07_population.png',dpi=180);plt.close(fig)

fig,ax=plt.subplots(figsize=(7.1,3.65))
for gam,label in (([0,1,0,1],'paired rates: no coherence'),([0,2,0,0],'asymmetric site noise: coherence leakage')):
    g=np.array(gam,dtype=float);K=h-0.5j*np.diag(g)
    coher=np.array([abs(expm(-1j*K*t)[M,0]) for t in times])
    ax.plot(times,coher,label=label,linewidth=1.7)
ax.set(xlabel='time ($J=1$)',ylabel=r'$|f_{y x}(t)|$',title='Coherence versus dephasing symmetry')
ax.grid(alpha=.22);ax.legend(fontsize=8);fig.tight_layout()
fig.savefig(FIG/'r07_coherence.pdf');fig.savefig(FIG/'r07_coherence.png',dpi=180);plt.close(fig)

mvals=np.arange(3,13);fig,ax=plt.subplots(figsize=(7.1,3.65))
for M in mvals:
    w=np.array([comb(2*a,a)*comb(2*(M-a),M-a) for a in range(1,M)],dtype=float)
    w/=np.max(w)
    ax.plot(np.arange(1,M)/M,w,marker='o',markersize=2.4,alpha=.55)
ax.set(xlabel='fractional location along a shortest arm $a/M$',ylabel='relative activation coefficient',title='Optimal local dephasing: shortest-arm near-endpoint sites')
ax.grid(alpha=.22);fig.tight_layout()
fig.savefig(FIG/'r07_noise_placement.pdf');fig.savefig(FIG/'r07_noise_placement.png',dpi=180);plt.close(fig)

report={'status':'PASS','checks':checks,'max_direct_equality_residual':maxerr,
        'exact_universal_n4_coefficient':'(gamma_1+gamma_3)*J**4/30',
        'proof_scope':'finite connected weighted graph, vacuum-one excitation, local projector dephasing',
        'computed_population_example':summary[0],
        'software':'numpy scipy matplotlib',
        'numerical_tests_are_not_formal_interval_proofs':True}
(RES/'r07_graph_noise_verification.json').write_text(json.dumps(report,indent=2)+'\n')
(RES/'r07_graph_noise_verification.txt').write_text('R07 PASS | checks=%d | max_direct_equality_residual=%.12e\n' %(checks,maxerr))
print(json.dumps(report,indent=2))
