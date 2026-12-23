"""R05: exact integer resonance algebra and ordinary float TG benchmarks.
All force calculations use the specified three-anchor Gaussian potential,
not a fitted collision network. Continuum quadrature and finite-mode
projection are numerical checks, not certified continuum error bounds.
"""
from pathlib import Path
from itertools import combinations, permutations
from collections import defaultdict
import csv, json, platform, sys
import numpy as np
import scipy
from scipy.special import expit
from numpy.polynomial.legendre import leggauss
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]; OUT=ROOT/'results'; FIG=ROOT/'figures'
SIGMA=.8; BETA=1.; MU=0.; PREF=2*np.pi*SIGMA**2
PERMS=[(s,(-1)**sum(s[i]>s[j] for i in range(3) for j in range(i+1,3))) for s in permutations(range(3))]
F=lambda p:expit(BETA*(MU-p*p))
h=lambda p:np.sin(.7*p)

def amplitude(p,q,sigma=SIGMA):
    # p,q broadcast, last axis is the triple. Assumes equal total momentum.
    a=0.
    for s,sign in PERMS:
        d=(q-p[...,list(s)])**2
        # avoid cancellation in squared-distance exponent
        a+=sign*(np.exp(-sigma*sigma*(d[...,0]+d[...,1])/2)+np.exp(-sigma*sigma*(d[...,0]+d[...,2])/2)+np.exp(-sigma*sigma*(d[...,1]+d[...,2])/2))
    return 2*np.pi*sigma*sigma*a

# Exact integer polynomial, no specialist solver required.
p=(-2,-1,3); q=(-3,1,2); coeff=[0]*53
for s,sgn in PERMS:
    d=[(q[i]-p[s[i]])**2 for i in range(3)]
    for i in range(3):coeff[sum(d)-d[i]]+=sgn
assert {i:a for i,a in enumerate(coeff) if a}=={52:-1,45:2,40:-1,20:1,18:1,13:-2,10:-2,8:1,2:1}
r=[]
for j in range(48):r.append(coeff[j+2]+3*(r[j-1] if j>=1 else 0)-3*(r[j-2] if j>=2 else 0)+(r[j-3] if j>=3 else 0))
back=[0]*53
for j,a in enumerate(r):
    for k,b in enumerate([1,-3,3,-1]):back[j+k+2]+=a*b
assert back==coeff and min(r)>0
# Kinematic, permutation and Hermiticity identities.
rng=np.random.default_rng(1201); p=rng.normal(size=(1024,3)); centre=p.mean(axis=1); rel=p-centre[:,None]; radius=np.linalg.norm(rel,axis=1)
e1=np.array([1.,-1,0])/np.sqrt(2);e2=np.array([1.,1,-2])/np.sqrt(6)
angle=rng.uniform(0,2*np.pi,len(p));q=centre[:,None]+radius[:,None]*(np.cos(angle)[:,None]*e1+np.sin(angle)[:,None]*e2)
a=amplitude(p,q); err=float(max(np.max(np.abs(a-amplitude(q,p))),np.max(np.abs(a+amplitude(p[:,[1,0,2]],q))),np.max(np.abs(a+amplitude(p,q[:,[1,0,2]])))))
assert err<1e-12; assert np.min(amplitude(p,p))>-1e-12
assert np.max(np.abs(p.sum(1)-q.sum(1)))<1e-12
assert np.max(np.abs((p*p).sum(1)-(q*q).sum(1)))<1e-12

# Exact projected finite-mode Fock-space force versus the independent
# disjoint-three and common-spectator-two transition formulas.
def fock_check():
    k=np.arange(-3,4,dtype=float)*.5; m=len(k); L=2*np.pi/.5; dim=1<<m
    triples=list(combinations(range(m),3)); groups=defaultdict(list)
    for t in triples:groups[sum(t)].append(t)
    V=np.zeros((dim,dim)); modes=np.arange(m)
    def op(state,i,create):
        if bool(state>>i&1)==create:return None
        return state^(1<<i),(-1)**((state&((1<<i)-1)).bit_count())
    for ts in groups.values():
        for P in ts:
            for Q in ts:
                v=amplitude(k[list(P)],k[list(Q)])/L**2
                for state in range(dim):
                    if not all(state>>i&1 for i in P):continue
                    s=state;sgn=1
                    for i in P:s,d=op(s,i,False);sgn*=d
                    for i in reversed(Q):
                        ret=op(s,i,True)
                        if ret is None:break
                        s,d=ret;sgn*=d
                    else:V[s,state]+=sgn*v
    occ=np.array([[s>>i&1 for i in modes] for s in range(dim)])
    E=occ@(k*k); Qh=occ@h(k); f=F(k); prob=np.prod(np.where(occ,f,1-f),axis=1)
    de=E[:,None]-E[None,:]; dh=Qh[:,None]-Qh[None,:]; eta=.2
    direct=float(np.sum(prob[None,:]*(V*dh)**2*eta/(eta*eta+de*de))/L)
    total=0.
    for ts in groups.values():
        for P in ts:
            for Q in ts:
                if set(P)&set(Q):continue
                pi,qi=list(P),list(Q); dE=np.sum(k[qi]**2)-np.sum(k[pi]**2); dH=np.sum(h(k[qi]))-np.sum(h(k[pi]));
                total+=np.prod(f[pi])*np.prod(1-f[qi])*(amplitude(k[pi],k[qi])/L**2*dH)**2*eta/(eta*eta+dE*dE)/L
    three=total; pairs=defaultdict(list)
    for t in combinations(range(m),2):pairs[sum(t)].append(t)
    for ts in pairs.values():
        for P in ts:
            for Q in ts:
                if set(P)&set(Q):continue
                pi,qi=list(P),list(Q); rs=[i for i in modes if i not in set(P)|set(Q)];
                av=np.array([amplitude(k[pi+[i]],k[qi+[i]]) for i in rs]); fr=f[rs]
                mean=float(av@fr); var=float((av*av)@(fr*(1-fr)))
                dE=np.sum(k[qi]**2)-np.sum(k[pi]**2); dH=np.sum(h(k[qi]))-np.sum(h(k[pi]));
                total+=np.prod(f[pi])*np.prod(1-f[qi])*(mean*mean+var)/L**4*dH*dH*eta/(eta*eta+dE*dE)/L
    assert np.max(np.abs(V-V.T))<1e-13 and abs(total-direct)<1e-13
    return dict(modes=m,hilbert_dimension=dim,eta=eta,direct=direct,three_channel=three,two_channel=total-three,channel_sum=total,absolute_error=abs(total-direct))
fock=fock_check()

# Actual TG three-particle-hole finite-volume force (momentum cutoff).
# The sums below have exact integer momentum and energy labels.
def finite_grid(step,K=4.):
    J=int(round(K/step)); k=np.arange(-J,J+1)*step; L=2*np.pi/step; f=F(k); hh=h(k)
    groups=defaultdict(list)
    for t in combinations(range(len(k)),3):groups[sum(t)].append(t)
    eta=np.array([.5,.25,.125,.0625]); totals=np.zeros(len(eta)); atom=0.; count=0
    for ts in groups.values():
        t=np.asarray(ts); p=k[t]; fp=np.prod(f[t],axis=1); fq=np.prod(1-f[t],axis=1); qh=hh[t].sum(1); ei=((t-J)**2).sum(1)
        for start in range(0,len(t),128):
            sl=slice(start,start+128); pp=p[sl,None,:]; qq=p[None,:,:]
            mask=~(t[sl,None,:,None]==t[None,:,None,:]).any(axis=(-1,-2))
            amp=amplitude(pp,qq); dh=qh[None,:]-qh[sl,None]; de_int=ei[None,:]-ei[sl,None]; de=de_int*step**2
            weights=fp[sl,None]*fq[None,:]*amp**2*dh**2*mask/L**5
            atom+=float(weights[de_int==0].sum());count+=int(mask.sum())
            totals+=np.array([np.sum(weights*e/(e*e+de*de)) for e in eta])
    return dict(step=step,L=L,modes=len(k),cutoff=J*step,ordered_triple_pair_count=count,resonant_atom_mass=atom,**{f'R_eta_{e}':float(v) for e,v in zip(eta,totals)})
rows=[finite_grid(s) for s in [.5,1/3,.25,.2,1/6]]

# Continuum coarea at zero: independent tensor quadrature in p and angle.
# The incoming cutoff is explicit; outgoing cutoff deliberately absent.
def shell_density(n,nt,K=5.):
    x,w=leggauss(n);x*=K;w*=K
    p=np.stack(np.meshgrid(x,x,x,indexing='ij'),axis=-1).reshape(-1,3); wp=np.prod(np.stack(np.meshgrid(w,w,w,indexing='ij'),axis=-1),axis=-1).ravel()
    th=2*np.pi*np.arange(nt)/nt; dirs=np.cos(th)[:,None]*e1+np.sin(th)[:,None]*e2
    total=0.
    for j in range(0,len(p),128):
        pp=p[j:j+128]; a0=pp.mean(1); R=np.linalg.norm(pp-a0[:,None],axis=1)
        q=a0[:,None,None]+R[:,None,None]*dirs[None,:,:]; dh=h(q).sum(-1)-h(pp).sum(-1)[:,None]
        z=amplitude(pp[:,None,:],q)**2*dh**2*np.prod(1-F(q),axis=-1)
        total+=float(np.sum(wp[j:j+128]*np.prod(F(pp),axis=1)*np.mean(z,axis=1))*2*np.pi)
    return total/(36*(2*np.pi)**5*2*np.sqrt(3))
shell=[dict(nodes=n,angles=nt,incoming_cutoff=K,g0=shell_density(n,nt,K)) for n,nt,K in [(18,64,5.),(24,96,5.),(32,128,5.),(36,160,6.)]]
assert all(r['g0']>0 for r in shell)
# Large-rapidity angular loss (apart from constant prefactors).
def loss(k0,n=20,nt=512):
    x,w=leggauss(n);x*=5;w*=5;xy=np.stack(np.meshgrid(x,x,indexing='ij'),axis=-1).reshape(-1,2); ww=np.outer(w,w).ravel()*np.prod(F(xy),axis=1)
    p=np.column_stack((np.full(len(xy),k0),xy)); centre=p.mean(1); R=np.linalg.norm(p-centre[:,None],axis=1)
    th=2*np.pi*np.arange(nt)/nt; dirs=np.cos(th)[:,None]*e1+np.sin(th)[:,None]*e2;total=0.
    for j in range(0,len(p),32):
        sl=slice(j,j+32); q=centre[sl,None,None]+R[sl,None,None]*dirs; z=amplitude(p[sl,None,:],q)**2*np.prod(1-F(q),axis=-1)
        total+=float(np.sum(ww[sl]*np.mean(z,axis=1))*2*np.pi)
    return total/(1-F(k0))
loss_rows=[dict(p=p,angular_loss=loss(p)) for p in [0,1,2,4,8,16,32]]
# Anti-Wick Gaussian smoothing: an explicit separable smooth symbol admits
# exact convolution. Local kernel convergence checked against exact limit.
# n0(X,k)=.6 exp(-X^2/2-k^2/2); heat kernel covariance epsilon/2.
def kernel(eps,X,T,u,v):
    a=1+eps/2; x=X+eps*(u+v)/2; b=1+4*T*T
    # analytic integral exp(-((x-2kT)^2+k*k)/(2*a)+i*k*(u-v))
    m=2*T*x/b; var=a/b; d=u-v
    return .6/a*np.sqrt(var/(2*np.pi))*np.exp(-x*x/(2*a*b)-var*d*d/2+1j*m*d)
local=[]
for eps in [.2,.1,.05,.025,.0125]:
    errs=[abs(kernel(eps,X,T,u,v)-kernel(0,X,T,u,v)) for X in [-1,0,.8] for T in [0,.4,1] for u,v in [(-.5,.5),(0,0),(.2,1.)]]
    local.append(dict(epsilon=eps,max_kernel_error=float(max(errs))))

def savecsv(name,rr):
    with (OUT/name).open('w') as f:w=csv.DictWriter(f,fieldnames=list(rr[0]));w.writeheader();w.writerows(rr)
savecsv('r05_force_grid.csv',rows);savecsv('r05_coarea.csv',shell);savecsv('r05_loss.csv',loss_rows);savecsv('r05_local_euler.csv',local)
fig,ax=plt.subplots(figsize=(6.4,3.7))
for e in [.5,.25,.125,.0625]:ax.plot([r['L'] for r in rows],[r[f'R_eta_{e}'] for r in rows],'o-',label=f'eta={e}')
ax.axhline(np.pi*shell[-1]['g0'],ls='--',color='k',label='continuum zero frequency (quadrature)');ax.set(xlabel='Ring length L (dimensionless)',ylabel='Three-pair Abel window');ax.ticklabel_format(axis='y',style='sci',scilimits=(0,0));ax.legend(fontsize=8);fig.tight_layout();fig.savefig(FIG/'r05_force.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(6.4,3.7));ax.plot([r['p'] for r in loss_rows],[r['angular_loss'] for r in loss_rows],'o-');ax.set(xlabel='Incoming momentum',ylabel='Angular loss integral (unscaled)');fig.tight_layout();fig.savefig(FIG/'r05_loss.pdf');plt.close(fig)
summary=dict(status='PASS',scope='exact integer polynomial, ordinary float projected Fock and continuum quadrature checks; no external solver or full weak-coupling limit',python=sys.version,platform=platform.platform(),numpy=np.__version__,scipy=scipy.__version__,sigma=SIGMA,beta=BETA,mu=MU,polynomial_coefficients=r,min_polynomial_coefficient=min(r),symmetry_error=err,fock_check=fock,finite_grid=rows,coarea=shell,loss=loss_rows,local_euler=local)
(OUT/'verification_r05.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
