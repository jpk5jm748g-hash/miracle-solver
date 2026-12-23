#!/usr/bin/env python3
"""Reproduce Gaussian-integral FCI, radial BO eigenproblem, control and yield.
All parameters are declared; manufacturing rates are synthetic, not device data.
"""
from pathlib import Path
import json, csv, platform
import numpy as np
import scipy
from scipy.special import erf
from scipy.linalg import eigh, expm
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh
from scipy.interpolate import PchipInterpolator
from scipy.optimize import minimize_scalar, differential_evolution
from scipy.integrate import solve_ivp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]
D=ROOT/'data'; F=ROOT/'figures'; D.mkdir(exist_ok=True); F.mkdir(exist_ok=True)
EH=27.211386245988; BOHR=.529177210903; HBAR=.6582119569 # eV fs
MU=1836.15267343/2; KB=8.617333262e-5
REF=-1.1744759314002167; RREF=1.4011

def boys(t):
    t=np.asarray(t); z=np.sqrt(np.maximum(t,1e-30))
    return np.where(t<1e-7,1-t/3+t*t/10, .5*np.sqrt(np.pi)*erf(z)/z)

def integrals(a, x, nuclei):
    a=np.asarray(a); x=np.asarray(x); n=(2*a/np.pi)**.75
    p=a[:,None]+a[None,:]; ab=a[:,None]*a[None,:]/p
    dist=(x[:,None]-x[None,:])**2
    P=(a[:,None]*x[:,None]+a[None,:]*x[None,:])/p
    K=n[:,None]*n[None,:]*np.exp(-ab*dist)
    S=K*(np.pi/p)**1.5
    T=ab*(3-2*ab*dist)*S
    V=sum(-2*np.pi/p*K*boys(p*(P-X)**2)*Z for X,Z in nuclei)
    pp=p[:,:,None,None]; qq=p[None,None,:,:]
    eri=2*np.pi**2.5/(pp*qq*np.sqrt(pp+qq))*K[:,:,None,None]*K[None,None,:,:]*boys(pp*qq/(pp+qq)*(P[:,:,None,None]-P[None,None,:,:])**2)
    return S,T+V,eri

def basis(R, mode, atom=False):
    if mode=='STO-3G':
        a=np.array([3.42525091,.62391373,.16885540]); c=np.array([.15432897,.53532814,.44463454]); C=c[:,None]
    else:
        a=np.geomspace(.055,22.0,int(mode)); C=np.eye(len(a))
    if atom: return a,np.zeros(len(a)),C
    return np.tile(a,2),np.repeat([-R/2,R/2],len(a)),scipy.linalg.block_diag(C,C)

def orth(S,C):
    v,U=eigh(C.T@S@C); keep=v>1e-9
    return C@(U[:,keep]/np.sqrt(v[keep])),float(v.min()),int(keep.sum())

def atom(mode):
    a,x,C=basis(0,mode,True); S,h,_=integrals(a,x,[(0,1)]); X,_,_=orth(S,C)
    return float(eigh(X.T@h@X,eigvals_only=True)[0])

def fci(R,mode,details=False):
    a,x,C=basis(R,mode); S,h,g=integrals(a,x,[(-R/2,1),(R/2,1)])
    X,smin,n=orth(S,C); h=X.T@h@X
    g=np.einsum('ia,jb,kc,ld,ijkl->abcd',X,X,X,X,g,optimize=True)
    I=np.eye(n); H=np.kron(h,I)+np.kron(I,h)+g.transpose(0,2,1,3).reshape(n*n,n*n)
    H=(H+H.T)/2; e,v=eigh(H,subset_by_index=[0,0]); psi=v[:,0]; residual=np.linalg.norm(H@psi-e[0]*psi)
    exchange=np.linalg.norm(psi.reshape(n,n)-psi.reshape(n,n).T)
    if details:return float(e[0]+1/R),float(residual),float(exchange),smin,n
    return float(e[0]+1/R)

def table(name,rows):
    with (D/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

def savefig(name):
    plt.tight_layout(); plt.savefig(F/name,dpi=180); plt.close()

summary={}; basisrows=[]
for mode in ['STO-3G',4,6,8]:
    ea=atom(mode); e,res,sym,smin,n=fci(RREF,mode,True)
    opt=minimize_scalar(lambda r:fci(r,mode),bounds=(1.0,2.1),method='bounded',options={'xatol':1e-7})
    basisrows.append(dict(basis=str(mode),orbitals=n,E_atom_Eh=ea,E_at_reference_Eh=e,error_Eh=e-REF,R_opt_bohr=opt.x,E_min_Eh=opt.fun,De_eV=(2*ea-opt.fun)*EH,residual_Eh=res,exchange_residual=sym,min_overlap_eigenvalue=smin))
    assert res<1e-8 and sym<1e-7 and e>=REF-1e-8
summary['basis']=basisrows; table('basis.csv',basisrows)
mode=8
# Dense near minimum, wider grid outside; finer grid independently for interpolation check.
Rs=np.unique(np.r_[np.linspace(.45,3.0,90),np.linspace(3.0,12,61),RREF]); Es=np.array([fci(r,mode) for r in Rs]);
assert np.all(np.isfinite(Es)); table('bo_curve.csv',[dict(R_bohr=r,E_Eh=e) for r,e in zip(Rs,Es)])
V=PchipInterpolator(Rs,Es); ea=atom(mode)
plt.figure(figsize=(6,3.4)); plt.plot(Rs,(Es-2*ea)*EH,label='8 s primitives / H, FCI'); plt.axhline(0,color='0.5',ls='--',label='same-basis atomic threshold'); plt.scatter([RREF],[(REF+1)*EH],s=24,label='reference (exact atomic threshold)'); plt.xlim(.65,7); plt.ylim(-5.4,8); plt.xlabel('Internuclear distance (bohr)'); plt.ylabel('Energy relative to dissociation (eV)'); plt.legend(fontsize=8); savefig('bo_curve.pdf')

def nuclear(N, maxR=12, potential=V, nstates=12):
    r=np.linspace(.45,maxR,N+2)[1:-1]; dx=r[1]-r[0]; k=1/(2*MU*dx*dx)
    H=diags([-k*np.ones(N-1),2*k+potential(r),-k*np.ones(N-1)],[-1,0,1],format='csr')
    e,u=eigsh(H,k=nstates,which='SA',tol=2e-11,v0=np.sin(np.pi*np.arange(1,N+1)/(N+1)))
    ix=np.argsort(e); e=e[ix]; u=u[:,ix]
    for j in range(nstates):
        if u[np.argmax(abs(u[:,j])),j]<0:u[:,j]*=-1
    return r,e,u,float(np.linalg.norm(H@u-u*e,axis=0).max())
nucrows=[]
for N in [600,1200,2400]:
    r,e,u,res=nuclear(N)
    nucrows.append(dict(N=N,D0_eV=(2*ea-e[0])*EH,spacing_eV=(e[1]-e[0])*EH,ground_Eh=e[0],residual_Eh=res))
summary['nuclear']=nucrows; table('nuclear.csv',nucrows)
# independent interpolation refinement near minimum, no extrapolation
Rfine=np.sort(np.unique(np.r_[Rs,(Rs[:-1]+Rs[1:])/2])); Ef=np.array([fci(r,mode) for r in Rfine]); Vf=PchipInterpolator(Rfine,Ef)
r2,e2,u2,res2=nuclear(2400,potential=Vf)
summary['interpolation_check']={'max_midpoint_error_eV':float(max(abs(V(Rfine)-Ef))*EH),'spacing_change_eV':float(((e2[1]-e2[0])-(e[1]-e[0]))*EH),'ground_change_eV':float((e2[0]-e[0])*EH)}
table('bo_curve_refined.csv',[dict(R_bohr=x,E_Eh=y) for x,y in zip(Rfine,Ef)])
r,e,u=r2,e2,u2
# Gaussian scalar modulation along bond coordinate. It is an idealized control,
# not an electric-dipole transition or a calibrated apparatus.
G=np.exp(-.5*((r-1.05)/.27)**2); M=u.T@(G[:,None]*u); E=(e-e[0])*EH
A=.03; T=2*np.pi*HBAR/(A*abs(M[0,1])); omega=E[1]/HBAR

def drive(k,rtol):
    d=E[:k,None]-E[None,:k]; mat=M[:k,:k]; init=np.zeros(k,complex); init[1]=1
    def rhs(t,c):
        envelope=np.sin(np.pi*t/T)**2
        return -1j*A/HBAR*envelope*np.cos(omega*t)*((mat*np.exp(1j*d*t/HBAR))@c)
    sol=solve_ivp(rhs,[0,T],init,rtol=rtol,atol=rtol*.01,method='DOP853',t_eval=np.linspace(0,T,501),max_step=1.0)
    assert sol.success
    return sol.t,abs(sol.y)**2
ctrlrows=[]
for k,tol in [(6,1e-8),(12,1e-8),(12,1e-10)]:
    t,P=drive(k,tol); ctrlrows.append(dict(states=k,rtol=tol,F_ground=P[0,-1],leakage_other=float(P[2:,-1].sum()),norm_error=float(np.max(abs(P.sum(axis=0)-1)))))
summary['vibrational_control']={'A_eV':A,'T_fs':T,'transition_eV':E[1],'M01':float(M[0,1]),'rows':ctrlrows}; table('vib_control.csv',ctrlrows)
table('vib_trajectory.csv',[dict(t_fs=tt,p0=p0,p1=p1,other=oth) for tt,p0,p1,oth in zip(t,P[0],P[1],P[2:].sum(axis=0))]);
plt.figure(figsize=(6,3.4)); plt.plot(t,P[0],label='v=0'); plt.plot(t,P[1],label='v=1'); plt.plot(t,P[2:].sum(axis=0),label='other retained states'); plt.xlabel('Time (fs)'); plt.ylabel('Population'); plt.ylim(-.02,1.02); plt.legend(); savefig('vib_control.pdf')
# 3-state manufacturing model in ns units; A,B,irreversible fault L.
# H in angular frequency units; k_down/up, dephasing, two leakage rates.
def jump(i,j):
    L=np.zeros((3,3),complex); L[i,j]=1; return L
Z=np.diag([1,-1,0]); X=jump(0,1)+jump(1,0); I=np.eye(3); rho0=jump(0,0).reshape(-1,order='F')
DOWN=.008; PHI=.003; LOSS_A=.002; LOSS_B=.003; TEMP=300.; GAP=float(E[1]); UP=DOWN*np.exp(-GAP/(KB*TEMP))

def generator(om,delta,scale=1.):
    H=(om*X+delta*Z)/2; L=-1j*(np.kron(I,H)-np.kron(H.T,I))
    for rate,J in [(DOWN,jump(1,0)),(UP,jump(0,1)),(PHI,Z),(LOSS_A,jump(2,0)),(LOSS_B,jump(2,1))]:
        Q=J.conj().T@J
        L+=scale*rate*(np.kron(J.conj(),J)-.5*np.kron(I,Q)-.5*np.kron(Q.T,I))
    return L

def state(om,delta,time,scale=1.):
    G=generator(om,delta,scale); R=(expm(time*G)@rho0).reshape(3,3,order='F'); return R
cases=[(a,d,s) for a in [.98,1.,1.02] for d in [-.2,0,.2] for s in [1.,1.5]]
def objective(t):return -min(state(10*a,d,t,s)[1,1].real for a,d,s in cases)
opt=minimize_scalar(objective,bounds=(.27,.35),method='bounded',options={'xatol':1e-12}); tt=float(opt.x)
rows=[]; maxtrace=0; mineig=1; maxode=0
for a,d,s in cases:
    R=state(10*a,d,tt,s); G=generator(10*a,d,s)
    sol=solve_ivp(lambda t,y:G@y,[0,tt],rho0,rtol=1e-11,atol=1e-13,method='DOP853'); maxode=max(maxode,float(np.max(abs(sol.y[:,-1]-R.reshape(-1,order='F')))))
    maxtrace=max(maxtrace,abs(np.trace(R)-1)); mineig=min(mineig,float(eigh((R+R.conj().T)/2,eigvals_only=True).min()))
    rows.append(dict(amplitude_factor=a,detuning_rad_per_ns=d,rate_scale=s,time_ns=tt,p_A=R[0,0].real,p_B=R[1,1].real,p_L=R[2,2].real))
worst=min(x['p_B'] for x in rows); nominal=float(state(10,0,tt)[1,1].real)
# continuous box trace-distance certificate relative to ideal resonant pi pulse.
# Ideal at time tt has p=sin²(10 tt/2), not assumed exactly one.
# Sharper: compare with the unitary at the same amplitude and detuning.
nu_min=9.8; nu_max=np.hypot(10.2,.2)
assert 0<=tt*nu_min/2<=tt*nu_max/2<=np.pi
unitary_lower=9.8**2/(9.8**2+.2**2)*min(np.sin(tt*nu_min/2)**2,np.sin(tt*nu_max/2)**2)
certificate=max(0,unitary_lower-tt*1.5*(DOWN+UP+PHI+LOSS_A+LOSS_B))
summary['manufacturing']={'gap_eV':GAP,'temperature_K':TEMP,'down_per_ns':DOWN,'up_per_ns':UP,'dephasing_per_ns':PHI,'loss_A_per_ns':LOSS_A,'loss_B_per_ns':LOSS_B,'T_ns':tt,'nominal':nominal,'grid_worst':worst,'continuous_lower':certificate,'unitary_lower':unitary_lower,'trace_error':maxtrace,'min_eigenvalue':mineig,'expm_ode_difference':maxode}; table('manufacturing_grid.csv',rows)
assert maxtrace<1e-11 and mineig>-1e-12 and maxode<1e-9 and worst>=certificate-1e-10
# Verification and reset: accept true B with sensitivity; accept false with fpr.
sens=.999; fpr=.001; p=certificate; g=p*sens; b=(1-p)*fpr; acc=g+b
rr=[]
for K in [1,2,3,4,5,8]:
    good=g/acc*(1-(1-acc)**K); bad=b/acc*(1-(1-acc)**K); reject=(1-acc)**K
    rr.append(dict(K=K,good=good,bad=bad,reject=reject,conditional_good=g/acc,expected_attempts=(1-(1-acc)**K)/acc,all_good_100_independent=good**100,all_good_100_union_lower=max(0,1-100*(1-good))))
summary['verification']={'sensitivity':sens,'false_positive':fpr,'rows':rr}; table('verification.csv',rr)
plt.figure(figsize=(6,3.4)); plt.semilogy([v['K'] for v in rr],[v['reject'] for v in rr],'o-',label='exhausted / rejected'); plt.semilogy([v['K'] for v in rr],[v['bad'] for v in rr],'s-',label='false acceptance'); plt.xlabel('Maximum attempts'); plt.ylabel('Probability (conservative model)'); plt.legend(); savefig('retry.pdf')
# Seeded Monte Carlo check of the exact retry model, no physical data implied.
rng=np.random.default_rng(271828); n=200000; K=3; sample=rng.random((n,K)); done=np.zeros(n,bool); goodmask=np.zeros(n,bool); badmask=np.zeros(n,bool)
for j in range(K):
    newg=(~done)&(sample[:,j]<g); newb=(~done)&(sample[:,j]>=g)&(sample[:,j]<acc); goodmask|=newg; badmask|=newb; done|=newg|newb
mc=np.array([goodmask.mean(),badmask.mean(),(~done).mean()]); expected=np.array([rr[2]['good'],rr[2]['bad'],rr[2]['reject']]); assert np.all(abs(mc-expected)<6*np.sqrt(expected*(1-expected)/n)+6/n)
summary['monte_carlo']={'n':n,'seed':271828,'K':K,'observed':mc.tolist(),'expected':expected.tolist()}
summary['environment']={'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,'matplotlib':matplotlib.__version__}
(D/'results.json').write_text(json.dumps(summary,indent=2,default=float)+'\n'); print(json.dumps(summary,indent=2,default=float))
