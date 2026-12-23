"""R06: exact combinatorial checks, floating-point illustrations and synthesis tests.
Run from archive root with OPENBLAS_NUM_THREADS=1 python code/r06_verify.py.
No stochastic calculation is used to prove a limiting speed or localization.
"""
import itertools, json, math, platform, functools
from pathlib import Path
from fractions import Fraction
import numpy as np
import scipy
from scipy.linalg import eigh, expm
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]
rng=np.random.default_rng(6092026)
result={'versions':{'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__},'seed':6092026}
# Every support pair, including empty, for all cube edges and all three marks.
s=np.arange(256,dtype=np.int64); unions=s[:,None]|s[None,:]; count=0
for i in range(8):
    for j in range(i+1,8):
        if (i^j).bit_count()!=1: continue
        a,b=1<<i,1<<j; ab=a|b
        for z in (a,b,ab):
            f=np.where(s&ab,(s&~ab)|z,s)
            assert np.array_equal(f[unions], f[:,None]|f[None,:])
            count+=unions.size
result['exact_additivity_checks']=count
# Exact spectral multiplicities and perturbation splitting; numerator in units epsilon/2^n.
rows=[]
for n in range(2,17):
    D=1<<n; signs=[(2*m-(D-1)) for m in range(D)]
    # H0/J is n-2 popcount; epsilon/J=1/4, common scale 4D.
    es=[4*D*(2*m.bit_count()-n)+signs[m] for m in range(D)]
    assert len(set(es))==D
    multiplicities=np.bincount([m.bit_count() for m in range(D)],minlength=n+1)
    assert int(multiplicities@multiplicities)==math.comb(2*n,n)
    p0=Fraction(math.comb(2*n,n),D*D); p1=Fraction(1,D)
    rows.append({'n':n,'H0_plateau':str(p0),'split_plateau':str(p1),'ratio':float(p0/p1)})
result['exact_spectral_counts']=rows
# Common-mark graphical simulation of union-preserving dynamics, tracked descendant singleton.
@functools.lru_cache(None)
def neighbors(x):
    return tuple(tuple(v+(step if k==j else 0) for k,v in enumerate(x)) for j in range(len(x)) for step in (-1,1))
def edge(a,b): return (a,b) if a<b else (b,a)
def simulate(dim, checkpoints, split=None):
    origin=(0,)*dim; S={origin}; active=[]; idx={}; A=None; seedpos=None; changes=0
    def add(e):
        if e not in idx: idx[e]=len(active);active.append(e)
    def rem(e):
        if e in idx:
            i=idx.pop(e);last=active.pop()
            if i<len(active): active[i]=last;idx[last]=i
    for b in neighbors(origin): add(edge(origin,b))
    time=0.; obs=[]; sub=[]; coupled=0
    for target in checkpoints:
        while True:
            wait=rng.exponential(1/len(active))
            if time+wait>target: time=target; break
            time+=wait
            a,b=active[int(rng.integers(len(active)))]; mark=int(rng.integers(5)); new={a} if mark==0 else ({b} if mark==1 else {a,b})
            if A is not None and (a in A or b in A): A.difference_update((a,b));A.update(new)
            S.difference_update((a,b));S.update(new)
            for u in (a,b):
                for v in neighbors(u):
                    e=edge(u,v)
                    if u in S or v in S:add(e)
                    else:rem(e)
            if A is not None: assert A<=S; coupled+=1
            changes+=1
        obs.append(max(x[0] for x in S))
        if split is not None and target==split:
            seed=max(S);seedpos=seed[0]; A={seed}
        if A is not None: sub.append(max(x[0] for x in A)-seedpos)
    return obs,sub,coupled,changes
# fixed finite times: not an estimate of the exact infinite-time speed.
checkpoints=[.5,1.,2.,3.,4.]; samples=[]; coupling=0; events=0; descendant=[]
for _ in range(48):
    a,b,c,e=simulate(3,checkpoints,split=1.);samples.append(a);descendant.append(b);coupling+=c;events+=e
samples=np.array(samples);descendant=np.array(descendant)
assert np.all(samples[:,1,None]+descendant<=samples[:,1:])
np.savez_compressed(ROOT/'data/r06_front_samples.npz',time=checkpoints,front=samples,descendant=descendant)
result['front_3d']={'paths':len(samples),'events':events,'coupled_events':coupling,'times':checkpoints,'mean_front':samples.mean(axis=0).tolist(),'standard_error':(samples.std(axis=0,ddof=1)/np.sqrt(len(samples))).tolist(),'mean_ratio':(samples.mean(axis=0)/checkpoints).tolist()}
# Exact continuous-time 1D reference: up-rate 4/5, down-rate 1/5; MC sanity check only.
one=np.array([simulate(1,[2.5])[0][0] for _ in range(512)])
np.save(ROOT/'data/r06_front_1d_samples.npy',one)
result['front_1d']={'paths':len(one),'t':2.5,'mean':float(one.mean()),'expected_mean':1.5,'var':float(one.var(ddof=1)),'expected_var':2.5}
# Anderson eigenfunction correlators (the analytic bound is separate).
n=48; x=n//2; rmax=12; anderson=[]; raw_anderson=[]
for W in (1.,8.,64.,128.):
    arr=[]; worst=0.
    for _ in range(96):
        H=np.diag(rng.uniform(-W,W,n))+np.diag(np.ones(n-1),1)+np.diag(np.ones(n-1),-1)
        e,U=eigh(H); Q=np.abs(U[x,:])@np.abs(U[x:x+rmax+1,:]).T;arr.append(Q)
        worst=max(worst,float(np.linalg.norm(H@U-U*e,'fro')/np.linalg.norm(H,'fro')))
    arr=np.array(arr);raw_anderson.append(arr); q=4/math.sqrt(W); bound=None if q>=1 else [min(1.,2*(1+2/W)*q**r/(1-q)) for r in range(rmax+1)]
    anderson.append({'W':W,'samples':len(arr),'mean_Q':arr.mean(axis=0).tolist(),'standard_error':(arr.std(axis=0,ddof=1)/np.sqrt(len(arr))).tolist(),'analytic_bound':bound,'max_relative_eigen_residual':worst})
np.savez_compressed(ROOT/'data/r06_anderson_samples.npz',disorder=[1.,8.,64.,128.],Q=np.asarray(raw_anderson))
result['anderson']=anderson
# Schur complement ratio identity, deterministic seeded test.
res=[]
for _ in range(32):
    H=np.diag(rng.uniform(-10,10,8))+np.diag(np.ones(7),1)+np.diag(np.ones(7),-1);z=rng.uniform(-3,3)+.7j
    G=np.linalg.inv(H-z*np.eye(8));ix=3; keep=[j for j in range(8) if j!=ix];g=np.linalg.inv(H[np.ix_(keep,keep)]-z*np.eye(7));res.append(np.max(np.abs(G[keep,ix]+G[ix,ix]*(g@H[keep,ix]))))
result['schur_max_abs_residual']=float(max(res))
# Numerical two-level QR decomposition, followed by exact architectural identity checks.
worst=0.; units=[]
for n in (2,4,8,16,32):
    for _ in range(4):
        Z=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)); U,R=np.linalg.qr(Z);U=U*(np.diag(R)/np.abs(np.diag(R)))
        M=U.copy(); gs=[]
        for i in range(n-1):
            for j in range(n-1,i,-1):
                a,b=M[i,i],M[j,i];h=math.sqrt(abs(a)**2+abs(b)**2)
                if h==0:continue
                G=np.array([[a.conjugate(),b.conjugate()],[-b,a]])/h
                M[[i,j],:]=G@M[[i,j],:];gs.append((i,j,G))
        V=np.diag(np.diag(M))
        for i,j,G in reversed(gs):V[[i,j],:]=G.conj().T@V[[i,j],:]
        err=float(np.linalg.norm(V-U,'fro')/math.sqrt(n));worst=max(worst,err);units.append({'dimension':n,'rotations':len(gs),'relative_error':err})
result['qr_synthesis']={'cases':units,'max_relative_error':worst}
# Gray path transpositions, all unordered pairs on up to 6 qubits: correct two-level support.
ng=0
for q in range(1,7):
    for i,j in itertools.combinations(range(1<<q),2):
        path=[i];x=i
        for k in range(q):
            if ((i^j)>>k)&1:x^=1<<k;path.append(x)
        assert path[-1]==j and len(set(path))==len(path)
        p=list(range(1<<q))
        for a,b in zip(path[:-2],path[1:-1]): p[a],p[b]=p[b],p[a]
        assert {p[path[-2]],p[j]}=={i,j}
        ng+=1
result['exact_gray_pair_checks']=ng
# Stinespring isometry completion (random channels 2->2 and 4->2).
checks=[]
for k,l in ((1,1),(2,1),(1,2)):
    d,b=2**k,2**l; env=d*b; D=b*env
    for _ in range(4):
        U,_=np.linalg.qr(rng.normal(size=(D,D))+1j*rng.normal(size=(D,D)))
        V=U[:,:d].reshape(b,env,d); rho=np.diag(rng.random(d));rho/=np.trace(rho)
        a=np.einsum('bed,df,cef->bc',V,rho,V.conj());K=V.transpose(1,0,2); c=sum(T@rho@T.conj().T for T in K)
        checks.append(float(np.max(np.abs(a-c))))
result['stinespring']={'cases':len(checks),'max_abs_residual':max(checks)}
# Gate model dimension lower bound, exact integer values.
result['generic_gate_lower_bound']={str(k):((4**k-1)+15)//16 for k in range(1,17)}
# Device-independent statistical shot planning, not actual measurements.
result['bell_sampling']={'error':.01,'failure_probability':.01,'shots':math.ceil(math.log(200)/(2*.01**2))}
# Figure: no asymptotic fit. Localization curves are ensemble estimates and upper bounds.
fig,axs=plt.subplots(1,2,figsize=(10,3.65),layout='constrained')
t=np.array(checkpoints);axs[0].errorbar(t,samples.mean(0)/t,yerr=samples.std(0,ddof=1)/np.sqrt(len(samples))/t,fmt='o-',label='Finite-time mean / time (1 SE)');axs[0].axhline(1,ls='--',color='gray',label='R05 limiting lower bound');axs[0].axhline(3.8274645,ls=':',color='black',label='R05 limiting upper bound');axs[0].set(xlabel='Time (edge rate = 1)',ylabel='Front / time');axs[0].legend(fontsize=7)
for row in anderson:
    axs[1].semilogy(range(rmax+1),np.maximum(row['mean_Q'],1e-30),'o-',ms=2,label=f"W/J={row['W']:g}")
    if row['analytic_bound'] is not None:axs[1].semilogy(range(rmax+1),row['analytic_bound'],'--',lw=.9)
axs[1].set(xlabel='Site separation',ylabel='Mean eigenfunction correlator');axs[1].legend(fontsize=7);fig.savefig(ROOT/'figures/r06_benchmarks.pdf');plt.close(fig)
(ROOT/'data/r06_results.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
