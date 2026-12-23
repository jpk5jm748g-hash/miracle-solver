"""R06: ordinary floating-point benchmarks; no interval certificate or quantum kinetic-limit simulation.
Collision Galerkin forms use the R05 exact Gaussian Slater amplitude and a
continuous shell quadrature. Positive Ritz eigenvalues are NOT lower bounds
for the infinite-dimensional spectral gap. All rates in the Euler test are
normalized by the largest Ritz eigenvalue for numerical conditioning.
"""
from pathlib import Path
from itertools import permutations
import json, csv, platform
import numpy as np
import scipy
from scipy.special import expit
from scipy.linalg import expm
from scipy.integrate import quad
from numpy.polynomial.legendre import leggauss, legvander
from numpy.polynomial.hermite import hermgauss
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]; OUT=ROOT/'results'; FIG=ROOT/'figures'
OUT.mkdir(exist_ok=True); FIG.mkdir(exist_ok=True)
SIG=.8; BETA=1.; MU=0.; R=3.; DEG=10
KAPPA=np.pi/(72*np.sqrt(3)*(2*np.pi)**5)
PERMS=[(s,(-1)**sum(s[i]>s[j] for i in range(3) for j in range(i+1,3))) for s in permutations(range(3))]
f=lambda p:expit(-p*p)
w=lambda p:f(p)*(1-f(p))
def amp(p,q):
    a=0.
    for s,sgn in PERMS:
        d=(q-p[...,list(s)])**2
        a+=sgn*(np.exp(-SIG**2*(d[...,0]+d[...,1])/2)+np.exp(-SIG**2*(d[...,0]+d[...,2])/2)+np.exp(-SIG**2*(d[...,1]+d[...,2])/2))
    return 2*np.pi*SIG**2*a
# Gram orthonormal polynomials in L^2(w) on [-R,R].
x,z=leggauss(160); x=x*R; z=z*R
L=legvander(x/R,DEG); B=np.linalg.cholesky(L.T@((z*w(x))[:,None]*L)); B_inv=np.linalg.inv(B.T)
def basis(x):return legvander(np.asarray(x)/R,DEG)@B_inv
P=basis(x); V=P.T@((z*w(x)*2*x)[:,None]*P)
assert np.max(np.abs(P.T@((z*w(x))[:,None]*P)-np.eye(DEG+1)))<1e-12

def collision(n,angles):
    x,v=leggauss(n); x=x*R; v=v*R
    x2,x3=np.meshgrid(x,x,indexing='ij'); v2,v3=np.meshgrid(v,v,indexing='ij')
    theta=np.arange(angles)*2*np.pi/angles
    e1=np.array([1.,-1.,0.])/np.sqrt(2); e2=np.array([1.,1.,-2.])/np.sqrt(6)
    circle=np.cos(theta)[:,None]*e1+np.sin(theta)[:,None]*e2
    C=np.zeros((DEG+1,DEG+1)); maxinv=0.
    for i,x1 in enumerate(x):
        p=np.stack([np.full_like(x2,x1),x2,x3],axis=-1).reshape(-1,1,3)
        center=p.mean(-1,keepdims=True); radius=np.linalg.norm(p-center,axis=-1,keepdims=True)
        q=center+radius*circle[None,:,:]
        inside=np.max(np.abs(q),axis=-1)<=R
        weights=KAPPA*v[i]*(v2*v3).reshape(-1,1)*(2*np.pi/angles)*np.prod(f(p),axis=-1)*np.prod(1-f(q),axis=-1)*amp(p,q)**2*inside
        dh=basis(q).sum(-2)-basis(p).sum(-2)
        maxinv=max(maxinv,float(np.max(np.abs(dh[...,:3]))))
        D=dh.reshape(-1,DEG+1); C+=D.T@(weights.reshape(-1,1)*D)
    C=(C+C.T)/2
    assert maxinv<1e-11
    assert np.max(np.abs(C[:3]))<1e-20
    C[:3]=0.; C[:,:3]=0. # exact analytic invariant subspace, remove roundoff only
    ev=np.linalg.eigvalsh(C[3:,3:]); assert ev.min()>0
    return C,dict(nodes=n,angles=angles,degree=DEG,ritz_min=float(ev.min()),ritz_max=float(ev.max()),invariant_residual=maxinv)
convergence=[]
for n,angles in [(12,64),(18,96),(26,144)]:
    C,row=collision(n,angles); convergence.append(row);print('collision',row,flush=True)
scale=convergence[-1]['ritz_max']; Cn=C/scale
# Prepared macro Fourier mode on effective kinetic time normalized by scale.
A=V[:3,:3]; h0=np.zeros(DEG+1);h0[0]=1.; h0[2]=.2
T=.75; g=np.r_[expm(-1j*A*T)@h0[:3],np.zeros(DEG-2)]
errors=[]
for eps in [.2,.1,.05,.025,.0125,.00625]:
    sol=expm((-1j*V-Cn/eps)*T)@h0
    errors.append(dict(epsilon=eps,error=float(np.linalg.norm(sol-g)),micro=float(np.linalg.norm(sol[3:])),norm=float(np.linalg.norm(sol))))
assert errors[-1]['error']<errors[0]['error'] and all(a['norm']<=np.linalg.norm(h0)+1e-12 for a in errors)
# Full-line (not cutoff) exact thermodynamic formula, numerical moments.
m={str(j):quad(lambda p:p**j*w(p),-12,12,epsabs=1e-12,epsrel=1e-12)[0] for j in [0,2,4]}
sound=2*np.sqrt(m['4']/m['2']); print('sound',sound,flush=True)
# Static TBA stability for a genuinely nonquadratic source, finite-c c=1.
def tba(n,Rmax):
    p=np.linspace(-Rmax,Rmax,n); dz=p[1]-p[0]; v=np.ones(n)*dz;v[[0,-1]]*=.5
    W=p*p+.35*np.cos(.9*p)-.2*np.sin(1.2*p)
    Tmat=(v[None,:]/(np.pi*(1+(p[:,None]-p[None,:])**2)))
    d=np.zeros(n)
    for _ in range(5000):
        dn=Tmat@np.logaddexp(0,d-W)
        if np.max(np.abs(dn-d))<2e-14:d=dn;break
        d=dn
    ns=expit(d-W); rs=np.ones(n)/(2*np.pi)
    for _ in range(5000):
        rr=1/(2*np.pi)+Tmat@(ns*rs)
        if np.max(np.abs(rr-rs))<2e-14:rs=rr;break
        rs=rr
    rho=ns*rs
    from scipy.special import xlogy
    def entropy(r,s):
        fill=r/s;return -np.dot(v,s*(xlogy(fill,fill)+xlogy(1-fill,1-fill)))
    F0=np.dot(v,W*rho)-entropy(rho,rs)
    rows=[]
    for eta in [.2,.1,.05,.025]:
        r=rho*(1+eta*np.cos(p));s=1/(2*np.pi)+Tmat@r; fill=r/s
        assert min(fill)>=0 and max(fill)<1
        # stable Bernoulli KL via xlogy (avoid 0/0 in very small tails)
        kl=xlogy(fill,fill/ns)+xlogy(1-fill,(1-fill)/(1-ns))
        D=np.dot(v,s*kl); F=np.dot(v,W*r)-entropy(r,s)-F0
        d1=np.dot(v,np.abs(r-rho));q=ns.max();M=np.dot(v,r);bd=2*((1+q)*M+np.dot(v,ns)/(2*np.pi))/(1-q)**2*D
        assert abs(D-F)<1e-11 and d1*d1<=bd+1e-12
        rows.append(dict(perturbation=eta,free_energy_gap=float(F),kl=float(D),identity_residual=float(abs(D-F)),distance_squared=float(d1*d1),bound=float(bd)))
    return rows
static=tba(801,8.);print('static',static[-1],flush=True)
# Direct finite regulator ordered quantum determinant for a smooth Gaussian cloud.
# Periodic FFT propagation on [-8,8], Nyström quadrature of exact infinite-line
# Gaussian covariance; finite-box/sampling errors are not rigorously certified.
Tj=[0.,.4]; bcenter=[-.3,.5]; bw=[.8,1.0]; sj=[.7,-.9]; alpha=.6
hx,hv=hermgauss(80); X,K=np.meshgrid(hx,hx,indexing='ij'); ww=hv[:,None]*hv[None,:]
def tests(x,p,j):return np.exp(-(x+2*p*Tj[j]-bcenter[j])**2/(2*bw[j]**2))
# n0(1-n0) integral: Gaussian n0 and n0^2 evaluated separately.
S=np.array([[(2*alpha*np.sum(ww*tests(np.sqrt(2)*X,np.sqrt(2)*K,i)*tests(np.sqrt(2)*X,np.sqrt(2)*K,j))-alpha**2*np.sum(ww*tests(X,K,i)*tests(X,K,j)))/(2*np.pi) for j in range(2)] for i in range(2)])
lim=float(np.exp(-.5*np.array(sj)@S@np.array(sj)))
mult=[]
for eps,N in [(.2,128),(.1,256),(.05,512),(.025,1024)]:
    box=16.; dx=box/N; x=-box/2+np.arange(N)*dx; p=2*np.pi*eps*np.fft.fftfreq(N,d=dx)
    mid=(x[:,None]+x[None,:])/2; diff=x[:,None]-x[None,:]; s=1+eps/2
    G=dx*alpha/(eps*np.sqrt(2*np.pi*s))*np.exp(-mid**2/(2*s)-s*diff**2/(2*eps**2))
    # U^* diag(exp(i z b)) U using FFT column matrix
    Z=np.eye(N,dtype=complex); means=0.
    for j in range(2):
        U=np.fft.ifft(np.exp(-1j*Tj[j]*p*p/eps)[:,None]*np.fft.fft(np.eye(N),axis=0),axis=0)
        b=np.exp(-(x-bcenter[j])**2/(2*bw[j]**2))
        D=U.conj().T@(b[:,None]*U)
        means+=sj[j]*np.trace(G@D).real
        E=U.conj().T@(np.exp(1j*np.sqrt(eps)*sj[j]*b)[:,None]*U)
        Z=Z@E
    sign,lg=np.linalg.slogdet(np.eye(N)+G@(Z-np.eye(N)))
    val=sign*np.exp(lg-1j*np.sqrt(eps)*means)
    mult.append(dict(epsilon=eps,grid=N,real=float(val.real),imag=float(val.imag),limit=lim,absolute_error=float(abs(val-lim)),trace_scaled=float(eps*np.trace(G))))
    print('multitime',mult[-1],flush=True)
assert mult[-1]['absolute_error']<mult[0]['absolute_error']
# Finite-regulator exact unitary check for the new Dyson remainder.
H0=np.diag([0.,1.,2.]); pot=np.array([[0.,.3,.15],[.3,0.,.4],[.15,.4,0.]])
charge=np.diag([0.,1.,-1.]); F=1j*(pot@charge-charge@pot); prob=np.exp(-np.diag(H0));prob/=prob.sum(); t=3.; L0=1.
E=np.diag(H0); dE=E[:,None]-E[None,:]; coeff=float(np.sum(prob[None,:]*np.abs(F)**2*t*np.sinc(t*dE/(2*np.pi))**2))
dyson=[]
for lam in [.1,.05,.025,.0125]:
    U=expm(-1j*t*(H0+lam*pot)); delta=U.conj().T@charge@U-charge
    exact=float(np.dot(prob,np.diag(delta@delta).real)/(lam*lam*t))
    bd=2*lam*t*t*np.linalg.norm(pot,2)*np.linalg.norm(F,2)**2
    assert abs(exact-coeff)<=bd+1e-14
    dyson.append(dict(coupling=lam,exact=exact,second_order=coeff,error=abs(exact-coeff),bound=bd))

for name,rows in [('r06_collision',convergence),('r06_euler',errors),('r06_static',static),('r06_multitime',mult),('r06_dyson',dyson)]:
    with (OUT/(name+'.csv')).open('w') as g:
        wr=csv.DictWriter(g,fieldnames=list(rows[0]));wr.writeheader();wr.writerows(rows)
fig,ax=plt.subplots(figsize=(6,3.4));ax.loglog([r['epsilon'] for r in errors],[r['error'] for r in errors],'o-',label='Euler error');ax.loglog([r['epsilon'] for r in errors],[r['micro'] for r in errors],'s--',label='Nonconserved component');ax.set_xlabel('Normalized relaxation parameter');ax.set_ylabel('Hilbert norm');ax.legend();ax.grid(True,which='both',alpha=.25);fig.tight_layout();fig.savefig(FIG/'r06_euler.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(6,3.4));ax.loglog([r['epsilon'] for r in mult],[r['absolute_error'] for r in mult],'o-');ax.set_xlabel('Semiclassical parameter');ax.set_ylabel('Characteristic-function error');ax.grid(True,which='both',alpha=.25);fig.tight_layout();fig.savefig(FIG/'r06_multitime.pdf');plt.close(fig)
result=dict(status='PASS',environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,matplotlib=matplotlib.__version__),parameters=dict(beta=BETA,mu=MU,sigma=SIG,R=R,degree=DEG,kinetic_scale=scale),collision=convergence,cutoff_euler=errors,full_line_moments=m,sound_speed=float(sound),tba=static,multitime_covariance=S.tolist(),multitime=mult,dyson=dyson,limitations='Floating-point quadrature, Ritz values not gap lower bounds, finite-box FFT determinant, no interval or formal proof certificate, no exact perturbed many-body kinetic time simulation.')
(OUT/'verification_r06.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2),flush=True)
