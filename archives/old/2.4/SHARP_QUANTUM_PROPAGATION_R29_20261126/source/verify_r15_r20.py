#!/usr/bin/env python3
"""R15--R20 independent finite checks. No hardware data or formal interval claim.
Exact Fraction checks are distinguished from double precision comparisons.
"""
from pathlib import Path
from fractions import Fraction as F
import json, math
import numpy as np
from scipy.linalg import expm, eigvalsh
from scipy.sparse import csr_matrix, eye, kron as skron
from scipy.sparse.linalg import expm_multiply
from scipy.stats import poisson
from scipy.optimize import minimize_scalar
import sympy as sp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent.parent
FIG=ROOT/'figures'; OUT=ROOT/'results'; FIG.mkdir(exist_ok=True); OUT.mkdir(exist_ok=True)
counts={}; maxres={}; results={}
def ck(group, condition):
    assert condition, group
    counts[group]=counts.get(group,0)+1
def eq(group,a,b,tol=2e-10):
    err=float(np.max(np.abs(np.asarray(a)-np.asarray(b))))
    maxres[group]=max(maxres.get(group,0),err); ck(group,err<=tol)
def savefig(name):
    plt.tight_layout();plt.savefig(FIG/(name+'.pdf'),bbox_inches='tight');plt.savefig(FIG/(name+'.png'),dpi=170,bbox_inches='tight');plt.close()
def kron_all(ops):
    a=np.ones((1,1),complex)
    for b in ops:a=np.kron(a,b)
    return a
I=np.eye(2); X=np.array([[0,1],[1,0]],complex); Y=np.array([[0,-1j],[1j,0]]); Z=np.diag([1,-1]); n=np.diag([0,1]); up=np.array([[0,0],[1,0]])
def site(op,j,N):return kron_all([op if i==j else I for i in range(N)])
def lind(H,jumps,adj=False):
    H=csr_matrix(H); D=H.shape[0]; E=eye(D,format='csr',dtype=complex)
    L=(1j if adj else -1j)*(skron(E,H)-skron(H.T,E))
    for a in jumps:
        a=csr_matrix(a); b=a.conj().T@a
        L+=(skron(a.T,a.conj().T) if adj else skron(a.conj(),a))-.5*(skron(E,b)+skron(b.T,E))
    return L.tocsr()
def evolve(L,A,t):return expm_multiply(t*L,A.ravel(order='F')).reshape(A.shape,order='F')
def opnorm(A):return np.linalg.norm(A,2)
# E01: finite 2L cyclic momentum packet, not exponential suppression of the counter-winding.
packet=[]
for L in [128,256,512,1024,2048,4096]:
    N=2*L; w=L**.46; R=min(int(np.ceil(L**.75)),L//2-1)
    k=2*np.pi*np.fft.fftfreq(N); q=(k+np.pi/2+np.pi)%(2*np.pi)-np.pi
    h=np.zeros(N); m=np.abs(w*q)<1; h[m]=np.exp(-1/(1-(w*q[m])**2))
    h/=np.linalg.norm(h); psi=np.fft.ifft(h,norm='ortho'); rr=np.minimum(np.arange(N),N-np.arange(N)); mask=rr<=R
    delta=np.linalg.norm(psi[~mask]); a=psi*mask;a/=np.linalg.norm(a); b=np.roll(a,L)
    U=lambda v:np.fft.ifft(np.fft.fft(v,norm='ortho')*np.exp(-1j*L*np.cos(k)),norm='ortho')
    err=np.linalg.norm(U(a)-np.exp(-1j*np.pi*L/2)*b); bound=L/(6*w**3)+2*np.sqrt(2)*delta
    ck('E01_packet',err<=bound+2e-12); f=abs(np.vdot(b,U(a)))**2
    ck('E01_packet',f+2e-12>=max(0,1-bound)**2);packet.append([L,w,R,delta,f,bound])
results['packet']=packet
# E02: only loss commutes with the other two generators on vacuum+one excitation.
D=3; H=np.zeros((D,D));H[1,2]=H[2,1]=1
jump=[]; proj=[]
for j in (1,2):
    a=np.zeros((D,D));a[0,j]=1;jump.append(a);b=np.zeros((D,D));b[j,j]=1;proj.append(b)
K=lind(H,[]).toarray();Dph=lind(np.zeros_like(H),proj).toarray();Loss=lind(np.zeros_like(H),jump).toarray()
eq('E02_commutation',Loss@K-K@Loss,0);eq('E02_commutation',Loss@Dph-Dph@Loss,0);ck('E02_commutation',opnorm(K@Dph-Dph@K)>0)
# E03: exact rational paired Fourier sums for N=6, q=pi, J=gamma=s=1.
A=(2*F(1,10)+4*F(1,4))/6; naive=(2*F(1,2)+4*F(1,8))/6
ck('E03_resolvent',A/(1-A)==F(1,4));ck('E03_resolvent',naive/(1-naive)==F(1,3))
N=6; h=np.zeros((N,N));
for j in range(N):h[j,(j+1)%N]=h[(j+1)%N,j]=1
Dph=[np.diag(np.eye(N)[i]) for i in range(N)];L=lind(h,Dph).toarray();rho=np.diag(np.eye(N)[0]);R=np.linalg.solve(np.eye(N*N)-L,rho.ravel(order='F')).reshape((N,N),order='F')
eq('E03_resolvent',np.sum((-1)**np.arange(N)*R.diagonal()),.25)
# R15/R18 full algebra, noncommuting terms; direct adjoint action on a 4-site chain.
N=4; D=2**N; H=np.zeros((D,D),complex); M=np.zeros((N,N)); hs=[]; js=[]
for j in range(N-1):
    a=.27*(site(X,j,N)@site(X,j+1,N)+site(Y,j,N)@site(Y,j+1,N))+.19*site(Z,j,N)@site(Z,j+1,N)
    H+=a;hs.append(a);ell=2*opnorm(a);M[j:j+2,j:j+2]+=ell
for j in range(N):
    a=np.sqrt(.13)*site(n,j,N);js.append(a);M[j,j]+=2*opnorm(a)**2
L=lind(H,js,True);A=site(X,0,N); B=site(Y,3,N); B2=site(Z,2,N)
ck('R15_full_algebra',opnorm(hs[0]@hs[1]-hs[1]@hs[0])>0)
# Cut to vertices 0,1: use same global tensor product with outside identity.
Mcut=np.zeros_like(M);Mcut[:2,:2]=2*opnorm(hs[0]);Mcut[0,0]+=.26;Mcut[1,1]+=.26
Lcut=lind(hs[0],js[:2],True); lrrows=[];cutrows=[]
for t in np.linspace(.005,1,24):
    At=evolve(L,A,t); A0=evolve(Lcut,A,t); E=expm(t*M)
    e=opnorm(At@B-B@At);bound=2*E[0,3];ck('R15_full_algebra',e<=bound+2e-10)
    e2=opnorm(At@B2-B2@At);ck('R15_full_algebra',e2<=2*E[0,2]+2e-10)
    cut=opnorm(At-A0); tail=sum(E[0,j] for j in (2,3));ck('R18_truncation',cut<=tail+2e-10)
    mu=.8; a_mu=max(np.sum(M*np.exp(mu*np.abs(np.arange(N)[:,None]-np.arange(N))),axis=1)); weighted=np.exp(-2*mu)*np.expm1(a_mu*t)
    ck('R18_truncation',cut<=weighted+2e-10);lrrows.append([t,e,min(2,bound)]);cutrows.append([t,cut,min(2,tail),min(2,weighted)])
results['lr_chain']=lrrows;results['truncation']=cutrows
r=np.array(lrrows);plt.figure(figsize=(5.7,3.4));plt.semilogy(r[:,0],r[:,1],label='Direct full-algebra commutator');plt.semilogy(r[:,0],r[:,2],label='Path-matrix upper bound');plt.xlabel('Time (coupling units)');plt.ylabel('Operator norm');plt.grid(alpha=.25);plt.legend(fontsize=8);savefig('r20_lr_bound')
# R16 exact many-carrier directed exclusion process: full qutrit Lindblad matrix.
N=4;D=3**N;I3=np.eye(3);jump2=np.zeros((9,9));
for b in (1,2):jump2[b,3*b]=1 # |b,empty> -> |empty,b>
jumps=[kron_all([I3]*j+[jump2]+[I3]*(N-j-2)) for j in range(N-1)]
occ=np.diag([0,1,1]); H=sum(.31*kron_all([I3]*j+[np.kron(occ,occ)]+[I3]*(N-j-2)) for j in range(N-1))
L=lind(H,jumps); basis=[np.array([1,0]),np.array([0,1]),np.array([1,1])/np.sqrt(2),np.array([1,1j])/np.sqrt(2)];trail=np.array([0,1,1])/np.sqrt(2);empty=np.array([1,0,0]);
for u in basis:
    psi=kron_all([trail,np.r_[0,u],empty,empty]).ravel();rho=np.outer(psi,psi.conj())
    for t in [.12,.7,1.3,2.8]:
        out=evolve(L,rho,t); rec=np.trace(out.reshape(D//3,3,D//3,3),axis1=0,axis2=2);p=poisson.sf(1,t)
        target=np.zeros((3,3),complex);target[0,0]=1-p;target[1:,1:]=p*np.outer(u,u.conj());eq('R16_exclusion',rec,target)
# Dressed many-body mirror, all occupation sectors incl nonzero interacting phases.
mirror=[]
for N in range(3,7):
    D=2**N; w=math.sqrt((N*N)//4); lam=1/w; T=math.pi/(2*lam);H=np.zeros((D,D),complex)
    for j in range(N-1):
        J=lam*math.sqrt((j+1)*(N-j-1));H+=J*(site(up,j,N)@site(up.T,j+1,N)+site(up.T,j,N)@site(up,j+1,N))
    occs=np.array([[int(b) for b in f'{k:0{N}b}'] for k in range(D)]);theta=.73;W=np.exp(1j*theta*np.sum(occs[:,:-1]*occs[:,1:],axis=1));Hd=W[:,None]*H*W.conj()[None,:];ck('R16_mirror',opnorm(Hd-H)>0)
    U=expm(-1j*T*Hd);target=np.zeros_like(U)
    for j,b in enumerate(occs):
        m=int(b.sum());rev=int(f'{j:0{N}b}'[::-1],2);target[rev,j]=(-1j)**((N-1)*m)*(-1)**(m*(m-1)//2)
    eq('R16_mirror',U,target);mirror.append([N,T,opnorm(U-target)])
results['dressed_mirror']=mirror
plt.figure(figsize=(5.7,3.4));
for L in (16,64,256,1024):
    x=np.linspace(.5,1.5,250);plt.plot(x,poisson.sf(L-1,L*x),label=f'L={L}')
plt.axvline(1,ls='--',color='.4');plt.xlabel('Scaled time $\\nu t/L$');plt.ylabel('Arrival probability');plt.legend(fontsize=8);plt.grid(alpha=.25);savefig('r20_exclusion_front')
# R17 polynomial convolution in 1D finite windows; analytical constant uses full infinite sum.
for alpha in (2,3,4):
    S=2*float(sp.zeta(alpha))-1; C=2**(alpha+1)*S
    for r in (0,1,3,7,15,32):
        z=np.arange(-1000,1001);conv=np.sum((1+np.abs(z))**(-float(alpha))*(1+np.abs(r-z))**(-float(alpha)));ck('R17_convolution',conv<=C*(1+r)**(-alpha))
# R19 Schur channel Gram, capacity bounds for damping+dephasing and collective code.
def entropy(v):
    v=np.array(v);v=v[v>1e-15];return float(-np.sum(v*np.log2(v)))
def h2(x):return entropy([x,1-x])
def ci(p,c2,r):
    tr=1-r+r*p;disc=np.sqrt(max(0,(1-r-r*p)**2+4*r*(1-r)*c2));return h2(p*r)-entropy([r*(1-p),(tr+disc)/2,(tr-disc)/2])
def maximize(f):
    res=minimize_scalar(lambda x:-f(x),bounds=(1e-12,1-1e-12),method='bounded',options={'xatol':1e-12});return max(0.,f(0),f(1),-res.fun)
curves=[]
for p in (.55,.7,.8,.9,1.):
    for c2 in np.linspace(0,p,51):
        lower=maximize(lambda r:ci(p,c2,r));upper=min(maximize(lambda r:h2(p*r)-h2((1-p)*r)),1-h2((1+math.sqrt(c2/p))/2));
        if p+c2<=1+1e-13:upper=0.
        ck('R19_capacity',lower<=upper+1e-9);curves.append([p,c2,lower,upper])
        if abs(c2-p)<1e-12 or p==1: eq('R19_capacity_boundary',lower,upper,1e-8)
results['capacity_example']={'p':.8,'c2':.6,'lower':maximize(lambda r:ci(.8,.6,r)),'upper':min(maximize(lambda r:h2(.8*r)-h2(.2*r)),1-h2((1+math.sqrt(.6/.8))/2))}
# Collective Gaussian dephasing: Gram exact DFS and entropy checks.
bits=np.array([[0,0],[0,1],[1,0],[1,1]]);diff=bits[:,None,:]-bits[None,:,:]
for v in (0,.2,1,4,100):
    C=v*np.ones((2,2));G=np.exp(-.5*np.einsum('ijk,kl,ijl->ij',diff,C,diff));ck('R19_gaussian',eigvalsh(G).min()>-1e-12);eq('R19_gaussian',G[1,2],1)
    p=np.array([0,.5,.5,0]);env=np.sqrt(p)[:,None]*G*np.sqrt(p)[None,:];eq('R19_gaussian',entropy(p)-entropy(eigvalsh(env)),1)
r=np.array(curves);r=r[np.isclose(r[:,0],.8)];plt.figure(figsize=(5.7,3.4));plt.plot(r[:,1],r[:,2],label='Diagonal-input lower');plt.plot(r[:,1],r[:,3],label='Data-processing upper');plt.fill_between(r[:,1],r[:,2],r[:,3],alpha=.15);plt.axvline(.2,ls='--',color='.5',label='Exact zero threshold');plt.xlabel('$|c|^2$ at $p=0.8$');plt.ylabel('Q (qubits / independent use)');plt.legend(fontsize=8);plt.grid(alpha=.25);savefig('r20_capacity_bounds')
# R20 exact three-link finite MDP, all 19 state/action inequalities.
q=[F(1,2),F(1,3),F(1,4)];mu=[F(3,4),F(1,5),F(2,3)];states=list(range(7));full=7
def transitions(s,k):
    assert k & ~s == 0
    prob=[mu[i] if k>>i&1 else q[i] for i in range(3)];P=[F(0)]*7;r=F(0)
    for u in range(8):
        p=F(1)
        for i in range(3):p*=prob[i] if u>>i&1 else 1-prob[i]
        if u==full:r+=p;P[0]+=p
        else:P[u]+=p
    ck('R20_exact_mdp',sum(P)==1 and all(x>=0 for x in P));return P,r
def evaluate(pol):
    A=[];b=[]
    for s,k in enumerate(pol):
        P,r=transitions(s,k);A.append([F(1)]+[F(int(s==j))-P[j] for j in states[1:]]);b.append(r)
    sol=sp.Matrix(A).inv()*sp.Matrix(b);return F(sol[0]),[F(0)]+[F(v) for v in sol[1:]]
g,h=evaluate([s&5 for s in states]);ck('R20_exact_mdp',g==F(43,543));cert=[]
for s in states:
    for k in range(8):
        if k&~s:continue
        P,r=transitions(s,k);gap=g+h[s]-r-sum(p*v for p,v in zip(P,h));ck('R20_exact_mdp',gap>=0)
        if k==s&5:ck('R20_exact_mdp',gap==0)
        cert.append({'state':s,'retain':k,'gap':str(gap)})
gkeep,_=evaluate(states);greset,_=evaluate([0]*7);ck('R20_exact_mdp',g>gkeep>greset);results['repeater']={'q':list(map(str,q)),'mu':list(map(str,mu)),'rate':str(g),'bias':list(map(str,h)),'always_keep':str(gkeep),'always_reset':str(greset),'inequalities':cert}
plt.figure(figsize=(5.7,3.4));plt.bar(['Reset all','Keep all','Certified policy'],[float(greset)*1000,float(gkeep)*1000,float(g)*1000]);plt.ylabel('Ideal Bell pairs/s at 1 ms/slot');plt.grid(axis='y',alpha=.25);savefig('r20_mdp_rates')
results['counts']=counts;results['floating_max_residuals']=maxres;results['total_checks']=sum(counts.values());results['scope']='Exact rational MDP and E03; remaining numerical checks double precision. No hardware measurements.'
(OUT/'r20_verified_results.json').write_text(json.dumps(results,indent=2)+'\n');print('PASS',sum(counts.values()),counts);print('residuals',maxres);print('repeater',g,float(g)*1000,'capacity example',results['capacity_example'])
