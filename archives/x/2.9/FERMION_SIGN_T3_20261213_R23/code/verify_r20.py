"""R20 finite-instance checks. No external counting oracle implemented."""
import itertools as it, math, json, sys, platform
from pathlib import Path
import numpy as np
from scipy.linalg import expm, eigvalsh
import scipy
from scipy.special import logsumexp

rng=np.random.default_rng(20261203)
N=4; beta=0.83; U=np.array([7.2,8.1,9.0,7.7]); K=np.zeros((N,N),complex)
for i,j,t,phase in [(0,1,.71,.22),(1,2,.63,-.35),(2,3,.82,.48),(3,0,.59,math.pi+.31)]:
    K[i,j]=-t*np.exp(1j*phase); K[j,i]=K[i,j].conjugate()

def sector(p,r):
    up=[sum(1<<i for i in s) for s in it.combinations(range(N),p)]
    dn=[sum(1<<(i+N) for i in s) for s in it.combinations(range(N),r)]
    basis=[u|d for u in up for d in dn]; idx={s:i for i,s in enumerate(basis)}
    H=np.zeros((len(basis),len(basis)),complex); V=np.zeros(len(basis))
    for a,st in enumerate(basis):
        V[a]=sum(U[i]*((st>>i&1)-.5)*((st>>(N+i)&1)-.5) for i in range(N))
        for spin in (0,1):
            for i,j in it.product(range(N),repeat=2):
                ii=i+spin*N; jj=j+spin*N
                if i==j:
                    H[a,a]+=K[i,i]*(st>>ii&1); continue
                if not (st>>jj&1) or (st>>ii&1): continue
                lo,hi=sorted((ii,jj)); parity=(st>>(lo+1)&((1<<(hi-lo-1))-1)).bit_count()
                H[idx[st^(1<<ii)^(1<<jj)],a]+=K[i,j]*(-1)**parity
    assert np.max(abs(H-H.conj().T))<1e-14
    return H,V

Z=np.zeros((N+1,N+1)); sectors={}
for p,r in it.product(range(N+1),repeat=2):
    H,V=sector(p,r); sectors[p,r]=(H,V)
    Z[p,r]=np.exp(-beta*eigvalsh(H+np.diag(V))).sum()
C=np.linalg.norm(K,2)+U.max()/2
max_logstep=0.; adj=[]
for p,r in it.product(range(N+1),repeat=2):
    if r<N:
        value=math.log(Z[p,r+1]/Z[p,r])-math.log((N-r)/(r+1)); adj.append(abs(value))
    if p<N:
        value=math.log(Z[p+1,r]/Z[p,r])-math.log((N-p)/(p+1)); adj.append(abs(value))
max_logstep=max(adj); assert max_logstep<=beta*C+1e-12
D=sum(Z[p,N-p] for p in range(N+1)); assert Z[N//2,N//2]>=max(Z[p,N-p] for p in range(N+1))-1e-9

# Independently compute full positive symmetric transfer and HS coefficients.
def ep_batch(B):
    n=B.shape[-1]; out=np.ones((len(B),n+1),complex)
    for k in range(1,n+1):
        out[:,k]=sum(np.linalg.det(B[:,s,:][:,:,s]) for s in it.combinations(range(n),k))
    return out

cases=[]; sample=None; last=None
for M in (1,2,3):
    tau=beta/M; a=tau*U; g=np.expm1(a)
    low=4*g/(1+4*g); high=1/(1+4*g)
    labels=np.array(list(it.product((0,1),repeat=N*M)),np.int8).reshape(-1,M,N)
    X=np.where(labels==0,.5,1+2*g)
    prob=np.prod(np.where(labels==0,low,high),axis=(1,2))
    T=expm(-tau*K)@np.diag(np.exp(-a/2))
    B=np.broadcast_to(np.eye(N),(len(X),N,N)).astype(complex).copy()
    for l in range(M): B=(T[None,:,:]*X[:,l,None,:])@B
    f=ep_batch(B); pref=math.exp(beta*U.sum()/4)
    G=pref*(f.T@(prob[:,None]*f.conj()))
    ZM=np.zeros_like(Z)
    for (p,r),(H,V) in sectors.items():
        W=np.exp(-tau*V/2); S=W[:,None]*expm(-tau*H)*W[None,:]
        ZM[p,r]=np.sum(eigvalsh(S)**M)
    error=float(np.max(abs(G-ZM[:,::-1])/ZM[:,::-1])); assert error<1e-10
    S0=np.sum(abs(f)**2,axis=1); DM=pref*np.dot(prob,S0)
    roots=np.exp(2j*np.pi*np.arange(N+1)/(N+1))
    F=f@(roots[None,:]**np.arange(N+1)[:,None]); Q=abs(F)**2
    parseval=float(np.max(abs(Q.mean(axis=1)-S0)/S0)); assert parseval<1e-12
    pi=prob*S0/(prob@S0)
    moment=np.sum(pi[:,None,None]*f[:,:,None]*f[:,None,:].conj()/S0[:,None,None],axis=0)
    gram_error=float(np.max(abs(moment-G/DM))); assert gram_error<1e-12
    # Test actual joint angular/field reference sampling (exhaustive prefix oracle).
    joint=prob[:,None]*Q; joint/=joint.sum()
    approx_roots=np.round(roots.real,5)+1j*np.round(roots.imag,5)
    approx_F=f@(approx_roots[None,:]**np.arange(N+1)[:,None]); approx_S=(abs(approx_F)**2).mean(axis=1)
    phase_point=float(np.max(abs(approx_S/S0-1))); assert phase_point<.001
    ref_tv=float(.5*np.abs(prob*approx_S/(prob@approx_S)-pi).sum())
    eigmin=float(eigvalsh(G).min()); assert eigmin>=-1e-8
    rho=float(np.max(abs(np.log(ZM/Z))))
    lower_err=2*(beta*(2*N*np.linalg.norm(K,2)+U.sum()/4))**2/M
    for p,r in it.product(range(1,N),repeat=2):
        d=abs(p-N//2)+abs(r-N//2)
        lb=math.exp(-(beta*C+math.log(3))*d)/(N+1)
        assert Z[p,r]/D>=lb-1e-13
    cases.append(dict(M=M,fields=len(X),trace_relative_error=error,parseval_relative_error=parseval,gram_reference_absolute_error=gram_error,approximate_phase_pointwise_error=phase_point,phase_reference_tv=ref_tv,gram_min_eigenvalue=eigmin,trotter_max_log_error=rho))
    if M==3:
        p,r=3,2; obs=(f[:,p]*f[:,N-r].conj()/S0).real
        # draw angle, then sequential bits according to explicit restricted masses
        ns=60000
        angles=rng.choice(N+1,size=ns,p=joint.sum(axis=0))
        ids=np.empty(ns,dtype=int)
        for j in range(N+1):
            ix=np.flatnonzero(angles==j); a=joint[:,j]/joint[:,j].sum()
            ids[ix]=rng.choice(len(X),size=len(ix),p=a)
        est=float(obs[ids].mean()); se=float(obs[ids].std(ddof=1)/np.sqrt(ns)); exact=float(ZM[p,r]/DM)
        tv=float(.5*np.abs(np.bincount(ids,minlength=len(X))/ns-pi).sum())
        assert abs(est-exact)<6*se+1e-12
        # full spin-balanced fixed-charge sector cannot improve by a uniform real spin tilt
        # in the repulsive model. Check the actual reference means.
        means={}
        for w in (.25,.5,1.,2.,4.):
            D_w=sum(w**(2*k)*ZM[k,N-k] for k in range(N+1))
            means[str(w)]=float(w**N*ZM[3,3]/D_w)
        assert means['1.0']>=max(means.values())-1e-15
        sample=dict(draws=ns,physical_sector=[p,r],exact_reference_mean=exact,estimate=est,standard_error=se,empirical_full_field_tv=tv,spin_tilt_balanced_doped_reference_means=means,imaginary_part_max=float(np.max(abs((f[:,p]*f[:,N-r].conj()/S0).imag))))
        last=(ZM,DM)

# A genuine 3D, even torus: validate bipartite particle-hole condition and
# gauge-covariance of the full determinant with three nonzero hoppings.
L=4; sites=list(it.product(range(L),repeat=3)); loc={x:i for i,x in enumerate(sites)}; n=len(sites)
K3=np.zeros((n,n),complex); twists=(-1,1,-1)
for x in sites:
    i=loc[x]
    for d,t in enumerate((.31,.27,.19)):
        y=list(x); y[d]=(y[d]+1)%L; j=loc[tuple(y)]
        phase=.13*(1+x[(d+1)%3])+.08*x[(d+2)%3]
        val=-t*np.exp(1j*phase)*(twists[d] if x[d]==L-1 else 1)
        K3[i,j]=val; K3[j,i]=val.conjugate()
eta=np.array([(-1)**sum(x) for x in sites]); ph_error=float(np.max(abs(-eta[:,None]*K3.T*eta[None,:]-K3.conj())))
assert ph_error==0
Gphase=np.exp(1j*rng.uniform(-np.pi,np.pi,n)); K3g=Gphase[:,None]*K3*Gphase[None,:].conj()
fields=rng.uniform(.5,2.,(5,n)); U3=np.linspace(5.,9.,n); tau=.5/5

def logdet(kk):
    E=expm(-tau*kk); B=np.eye(n,dtype=complex)
    for x in fields: B=(E*(np.exp(-tau*U3/2)*x)[None,:])@B
    return np.linalg.slogdet(np.eye(n)+np.exp(.53j)*B)
s1,l1=logdet(K3); s2,l2=logdet(K3g)
gauge=max(float(abs(s1-s2)),float(abs(l1-l2))); assert gauge<1e-10
# Exact analytic obstruction exponent for an explicit intensive family.
beta_b,U_b,t_b,delta=2.,64.,1.,.25
kappa=beta_b*U_b*delta/2-6*beta_b*t_b-math.log(2)
assert kappa>0
# Interpolating the cut restores the same physical spin-symmetric model.
from scipy.integrate import quad
p,r=3,2
Hfull,V=sectors[p,r]; saved=K.copy(); K=K.copy()
for i,j in ((1,2),(3,0)): K[i,j]=K[j,i]=0
HB,_=sector(p,r); K=saved
HB=HB+np.diag(V); Tcut=Hfull+np.diag(V)-HB

def derivatives(s):
    Hs=HB+s*Tcut; ev,Q=np.linalg.eigh(Hs); A=Q.conj().T@Tcut@Q
    exp=np.exp(-beta*ev); zz=float(exp.sum()); z1=float(-beta*np.dot(exp,A.diagonal().real))
    # divided-difference form of the Kubo integral for Z''; stable near degeneracy
    gap=ev[:,None]-ev[None,:]; x=beta*gap; ratio=np.ones_like(x)
    mask=abs(x)>1e-9; ratio[mask]=np.expm1(x[mask])/x[mask]
    ratio[~mask]=1+x[~mask]/2+x[~mask]**2/6
    z2=float(beta**2*np.sum(abs(A)**2*exp[:,None]*ratio))
    return zz,z1,z2
z0,d0,_=derivatives(0); z1,_,_=derivatives(1); assert abs(d0)<1e-9
cdf_err=[]
for r0 in (0.,.23,.5,.87,1.):
    zz,dz,_=derivatives(r0)
    integ=quad(lambda x:(1-x)*derivatives(x)[2],0,r0,epsabs=1e-10,epsrel=1e-11)[0]
    exact=(zz+(1-r0)*dz)/z1
    cdf_err.append(abs(exact-(z0+integ)/z1))
assert max(cdf_err)<1e-10
coupling=dict(cdf_max_absolute_error=max(cdf_err),atom_probability=z0/z1,initial_derivative=d0)
out=dict(status='PASS',coupling=coupling,environment=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__,platform=platform.platform(),seed=20261203),canonical_sectors=25,adjacent_sector_edges=len(adj),max_abs_normalized_log_ratio=max_logstep,proven_log_ratio_bound=beta*C,central_spin_sector_fraction=float(Z[N//2,N//2]/D),cases=cases,sampling=sample,torus=dict(sites=n,twists=twists,particle_hole_error=ph_error,gauge_logdet_error=gauge),barrier=dict(beta=beta_b,U=U_b,t=t_b,delta=delta,kappa=kappa,log_upper_at_N64=-64*kappa))
print(json.dumps(out,indent=2)); Path(__file__).with_name('r20_results.json').write_text(json.dumps(out,indent=2)+'\n')
