# %% Setup
import os, sys, json, itertools, math, platform
from pathlib import Path
import numpy as np
import scipy
from scipy.linalg import expm, eigvalsh
from scipy.optimize import linprog
from numpy.linalg import norm, solve
import matplotlib.pyplot as plt
from importlib.metadata import version

out = Path.cwd()
R = {'environment': {'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,'jupyterlab':version('jupyterlab'), 'ipykernel':version('ipykernel')}, 'numerics':'floating-point independent model checks; no fabricated chip geometry'}
# %% Gaussian periodic Maxwell discretization
# L=2pi, normalized volume, k0 = (0,1,0), E0 transverse x-polarized.
# Solve exact alias class within a finite Fourier Galerkin truncation.
# Bound derived for infinite system; finite Galerkin obeys same estimate.
eta=.4; eps=1.5+1j*eta; chi=.7+.2j; k2=1.; k0=np.array([0,1,0]); e0=np.array([1.,0.,0.]); src=(1-k2*(eps+chi))*e0
hom=[]
for n in [8,12,16,24,32]:
    sig=1.6/np.sqrt(n) # L=2pi; h/sigma ->0 asymptotically
    # pick sigma moderately small at this grid, include aliases ±2n
    p=np.array([k0+n*np.array(a) for a in itertools.product(range(-2,3),repeat=3)])
    u=np.exp(-sig**2*np.sum(p*p,axis=1)/2)
    B=np.zeros((3*len(p),3*len(p)),complex)
    for j,v in enumerate(p):
        B[3*j:3*j+3,3*j:3*j+3]=(v@v-k2*eps)*np.eye(3)-np.outer(v,v)
    B-=k2*chi*np.kron(np.outer(u,u),np.eye(3))
    j0=np.where(np.all(p==k0,axis=1))[0][0]; rhs=np.zeros(3*len(p),complex); rhs[3*j0:3*j0+3]=src
    exact_local=np.zeros_like(rhs); exact_local[3*j0:3*j0+3]=e0
    e=solve(B,rhs)
    m=n//2; b=sig**2
    tau=3*(1+np.sqrt(np.pi/b))**2*2*np.exp(-b*m*m)/(-np.expm1(-b*(2*m+1)))
    upper=abs(chi)/eta*(2*np.sqrt(tau)+2*tau+sig**2)
    err=norm(e-exact_local)
    assert err<=upper+1e-12
    hom.append(dict(n=n,sigma=float(sig),error=float(err),bound=float(upper),linear_residual=float(norm(B@e-rhs))))
R['homogenization']=hom
print('Gaussian Maxwell:', hom[-1])
# %% Broadband synthesis and Pick constraints
# scalar subclass: polygonal norm LP (not exact SDP). Actual uniform feasible
# error bounded by dense-grid max + Lipschitz interpolation, using exact formula.
a=.25; S=1.0; nu0=1.437; I=np.linspace(1.1,1.9,81); target=lambda x: S/(x-nu0+1j*a)
bs=[]
for n in [9,17,33,65]:
    nu=np.linspace(1,2,n); K=1/(I[:,None]-nu[None,:]+1j*a); f=target(I)
    angles=np.linspace(0,2*np.pi,32,endpoint=False); A=[]; b=[]
    for ang in angles:
        ph=np.exp(-1j*ang); A.append(np.c_[np.real(ph*K), -np.ones(len(I))]); b.append(np.real(ph*f))
    A.append(np.r_[np.ones(n),0][None,:]); b.append(np.array([S]))
    sol=linprog(np.r_[np.zeros(n),1], A_ub=np.vstack(A),b_ub=np.concatenate(b),bounds=(0,None),method='highs'); assert sol.success
    w=np.maximum(sol.x[:n],0); w*=min(1,S/max(w.sum(),1e-300))
    xx=np.linspace(I[0],I[-1],4001)
    err=np.max(np.abs((1/(xx[:,None]-nu+1j*a))@w-target(xx)))
    mesh=0.5*np.max(np.diff(xx)); ub=err+2*S*mesh/a**2
    # exact target is feasible in measure class; rounded target certificate.
    nearest=np.min(np.abs(nu-nu0)); assert sol.fun<=S*nearest/a**2+1e-9
    bs.append(dict(nodes=n,lp_polygon_error=float(sol.fun),candidate_sample_error=float(err),candidate_uniform_bound=float(ub),mass=float(w.sum()),rounding_bound=float(S*nearest/a**2)))
zs=np.array([1.1+.3j,1.4+.6j,1.9+.2j]); nus=np.array([1.2,1.5,1.8]); rng=np.random.default_rng(20261129)
vs=rng.normal(size=(3,2))+1j*rng.normal(size=(3,2)); M=np.einsum('ai,aj->aij',vs,vs.conj()); F=lambda z: np.sum(M/(z-nus)[:,None,None],axis=0)
K=np.block([[-(F(z)-F(w).conj().T)/(z-w.conjugate()) for w in zs] for z in zs]); mineig=float(eigvalsh(K)[0]); assert mineig>-1e-10
R['broadband']={'scalar_lp':bs,'pick_min_eigenvalue':mineig}
print('Broadband:',bs[-1], 'Pick min eig',mineig)
# %% Saturated multi-excitation bound bands
# hard-core 4 spins, two photon modes, 2 total excitations, genuine sqrt occupation factors
N=4; modes=2; m=2; ep=1.; freqs=np.array([3.,3.4]); G=rng.normal(size=(N,modes))*.09
basis=[]
for s in itertools.product((0,1),repeat=N):
    for p in itertools.product(range(m+1),repeat=modes):
        if sum(s)+sum(p)==m: basis.append((s,p))
# P first
basis.sort(key=lambda sp:sum(sp[1])); ix={sp:i for i,sp in enumerate(basis)}; H=np.zeros((len(basis),len(basis)))
for j,(s,p) in enumerate(basis):
    H[j,j]=ep*sum(s)+np.dot(freqs,p)
    for k in range(N):
        for l in range(modes):
            if s[k] and p[l]<m:
                ss=list(s); pp=list(p); ss[k]=0; pp[l]+=1; i=ix[(tuple(ss),tuple(pp))]
                H[i,j]+=G[k,l]*np.sqrt(pp[l]); H[j,i]+=G[k,l]*np.sqrt(pp[l])
d=math.comb(N,m); Eplus=m*ep; Delta=eigvalsh(H[d:,d:])[0]-Eplus; t=norm(H[:d,d:],2); assert Delta>0
vals,U=np.linalg.eigh(H); shift=(np.sqrt(Delta**2+4*t*t)-Delta)/2; leakage=np.max(np.sum(np.abs(U[d:,:d])**2,axis=0)); leak_bound=t*t/(Delta*Delta+t*t)
assert vals[d-1]<=Eplus+1e-12 and vals[d]>=Eplus+Delta-1e-12 and vals[0]>=Eplus-shift-1e-12 and leakage<=leak_bound+1e-12
R['multiphoton']={'dimension':len(basis),'bound_band_dimension':d,'gap_parameter':float(Delta),'spectral_gap':float(vals[d]-vals[d-1]),'max_dressing':float(leakage),'dressing_bound':float(leak_bound),'energy_shift':float(Eplus-vals[0]),'shift_bound':float(shift)}
print('Multiphoton:',R['multiphoton'])
# %% Unbounded-photon thermodynamic pressure: total excitation sector summation
# Positive lower energy per total excitation yields an explicit tail upper bound.
from scipy.special import logsumexp
om=1.8; ep=1.4; g=.22; hop=-.08; mu=.1; beta=4.; step=.4; J0=2*abs(hop); delta=om-J0-mu-step
C=max(0.,mu+step-ep)+2*g*g/delta; Pstar=C+np.log(2/(-np.expm1(-beta*delta/2)))/beta; Dstar=Pstar/step
lam=.3; alpha=min(om-J0-mu-lam,ep-mu-g*g/lam); assert alpha>0

def weakcomps(q,L):
    if L==1: yield (q,); return
    for i in range(q+1):
        for rest in weakcomps(q-i,L-1): yield (i,)+rest

def spectrum(L,Q):
    basis=[]
    for s in itertools.product((0,1),repeat=L):
        if sum(s)<=Q: basis.extend((s,p) for p in weakcomps(Q-sum(s),L))
    ix={sp:i for i,sp in enumerate(basis)}; H=np.zeros((len(basis),len(basis)))
    for j,(s,p) in enumerate(basis):
        H[j,j]=(om-mu)*sum(p)+(ep-mu)*sum(s)
        for x in range(L):
            if s[x]:
                ss=list(s); pp=list(p); ss[x]=0; pp[x]+=1; i=ix[(tuple(ss),tuple(pp))]; H[i,j]+=g*np.sqrt(pp[x]); H[j,i]+=g*np.sqrt(pp[x])
            # directed terms; periodic multiplicities retained incl. L=2
            for r in [-1,1]:
                y=(x+r)%L
                if p[y]:
                    if x==y: H[j,j]+=hop*p[y]
                    else:
                        pp=list(p); pp[y]-=1; pp[x]+=1; i=ix[(s,tuple(pp))]; H[i,j]+=hop*np.sqrt(p[y]*pp[x])
    assert np.max(np.abs(H-H.T))<1e-12
    return eigvalsh(H)
pr=[]; Qmax=7
for L in [1,2,3,4]:
    Z=0.; Nsum=0.
    for Q in range(Qmax+1):
        ev=spectrum(L,Q); assert ev[0]>=alpha*Q-1e-10
        z=float(np.sum(np.exp(-beta*ev))); Z+=z; Nsum+=Q*z
    q=np.exp(-beta*alpha); start=Qmax+1; ratio=q*(start+L)/(start+1); assert ratio<1
    tail=2**L*math.comb(start+L-1,L-1)*q**start/(1-ratio)
    lo=np.log(Z)/(beta*L); hi=np.log(Z+tail)/(beta*L)
    assert lo>=0 and hi<=Pstar+1e-10
    pr.append(dict(L=L,pressure_lower=float(lo),pressure_upper=float(hi),tail_bound=float(tail),truncated_density=float(Nsum/(Z*L)),theorem_finite_size_bound=float(2*Dstar*J0/L)))
assert max(abs(pr[1]['pressure_lower']-pr[3]['pressure_upper']),abs(pr[1]['pressure_upper']-pr[3]['pressure_lower']))<=2*Dstar*J0/2+1e-12
R['pressure']={'beta':beta,'density_bound':float(Dstar),'alpha':float(alpha),'Qmax':Qmax,'boxes':pr}
print('Pressure:',pr[-1])
# %% Time-dependent Bell protocol and multimode converse
G=1.; a=.2; theta=np.pi/4; rows=[]
for T in [1,2,4,8,16,32,64,128,256,512,1024]:
    v=theta/T; H=np.array([[0,-v,0],[v,0,-1j*G],[0,-1j*G,-a]],complex)
    z=expm(T*H)[:,0]; F=float(abs(z[0])**2); deficit=1-F
    ub=min(1,2*theta**2*(2+theta)*np.hypot(G,a)/(G*G*T))
    lb=a/(G*G*T)*(np.sqrt(F)-np.sqrt(max(0,1-F)))**2 if F>=.5 else 0.
    assert deficit<=ub+1e-10 and deficit+1e-10>=lb
    rows.append(dict(T=T,fidelity=F,deficit=deficit,upper=float(ub),lower=float(lb)))
R['control']=rows
print('Time-dependent Bell:',rows[-1])
# %% Save reproducible outputs and plots
(out/'results_r3.json').write_text(json.dumps(R,indent=2)+'\n')
fig,ax=plt.subplots(figsize=(6.8,3.9)); ax.loglog([r['T'] for r in rows],[r['deficit'] for r in rows],'o-',label='Exact no-jump matrix exponential'); ax.loglog([r['T'] for r in rows],[r['upper'] for r in rows],'--',label='Proved upper bound'); xx=[r for r in rows if r['lower']>0]; ax.loglog([r['T'] for r in xx],[r['lower'] for r in xx],':',label='Multimode converse'); ax.set(xlabel='Dimensionless protocol duration GT',ylabel='Unconditional Bell infidelity'); ax.grid(True,which='both',alpha=.2); ax.legend(fontsize=8); fig.tight_layout(); fig.savefig(out/'control_r3.pdf'); plt.close(fig)
print('ALL R3 ASSERTIONS PASSED')
