"""R07 numerical cross-checks, not interval certificates or quantum kinetic simulations."""
from pathlib import Path
from itertools import permutations
import csv,json,platform
import numpy as np
import scipy
from scipy.special import expit,eval_hermitenorm,factorial
from scipy.linalg import expm,null_space
from numpy.polynomial.hermite import hermgauss
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]; OUT=ROOT/'results'; FIG=ROOT/'figures'
sig=.8; beta=1.; mu=0.; kap=np.pi/(72*np.sqrt(3)*(2*np.pi)**5)
perms=[(s,(-1)**sum(s[i]>s[j] for i in range(3) for j in range(i+1,3))) for s in permutations(range(3))]
f=lambda p:expit(-p*p); w=lambda p:f(p)*(1-f(p))
def amp(p,q):
    a=0.
    for s,sign in perms:
        d=(q-p[...,list(s)])**2
        a+=sign*(np.exp(-sig**2*(d[...,0]+d[...,1])/2)+np.exp(-sig**2*(d[...,0]+d[...,2])/2)+np.exp(-sig**2*(d[...,1]+d[...,2])/2))
    return 2*np.pi*sig**2*a
# High-energy inward jump, all tested channels on the exact elastic shell.
a,b,d=np.meshgrid(np.linspace(1,1.1,13),np.linspace(-1.1,-1,13),np.linspace(1,2,17),indexing='ij')
rows=[]
for x in [4,8,16,32,64,128,256]:
    z=np.sqrt(x*x-d); delta=d/(x+z); s=a+b+delta; D=np.sqrt(2*(a*a+b*b+d)-s*s)
    u=(s+D)/2; v=(s-D)/2
    p=np.stack([np.full_like(a,x),a,b],-1); q=np.stack([z,u,v],-1)
    A=amp(p,q); jac=np.sqrt(3)/(2*z*D)
    energy=float(np.max(np.abs(np.sum(p*p-q*q,axis=-1)))); momentum=float(np.max(np.abs(np.sum(p-q,axis=-1))))
    assert A.min()>0 and energy<1e-9 and momentum<1e-11
    rows.append(dict(p=x,min_amplitude=float(A.min()),min_p_times_jacobian=float((x*jac).min()),max_p_times_jacobian=float((x*jac).max()),energy_residual=energy,momentum_residual=momentum))
print('inward channels',rows,flush=True)
# Full-line Hermite quadrature (no imposed compact cutoff). Basis is w-orthonormal.
DEG=9
nodes,gw=hermgauss(128)
# stable multiplication by exp(p^2)*w(p)
wr=gw*expit(nodes*nodes)**2
def raw(x):return np.stack([eval_hermitenorm(j,np.sqrt(2)*x)/np.sqrt(factorial(j)) for j in range(DEG+1)],axis=-1)
B=raw(nodes); chol=np.linalg.cholesky(B.T@(wr[:,None]*B)); transform=np.linalg.inv(chol.T)
def basis(x):return raw(np.asarray(x))@transform
B=basis(nodes); V=B.T@((2*nodes*wr)[:,None]*B)
m2=float(np.dot(wr,nodes**2)); m4=float(np.dot(wr,nodes**4)); j=2*(nodes**3-m4/m2*nodes); jvec=B.T@(wr*j)
assert np.linalg.norm(jvec[:3])<1e-11
E1=np.array([1.,-1.,0.])/np.sqrt(2); E2=np.array([1.,1.,-2.])/np.sqrt(6)
def collision(n,nt):
    x,z=hermgauss(n); z=z*expit(x*x) # f*exp(p^2)
    a,b=np.meshgrid(x,x,indexing='ij'); za,zb=np.meshgrid(z,z,indexing='ij')
    t=np.arange(nt)*2*np.pi/nt; circ=np.cos(t)[:,None]*E1+np.sin(t)[:,None]*E2
    C=np.zeros((DEG+1,DEG+1)); inv=0.; production=np.zeros(3); linear=np.zeros(3)
    es=[.1,.05,.025]
    for i,x1 in enumerate(x):
        p=np.stack([np.full_like(a,x1),a,b],-1).reshape(-1,1,3)
        center=p.mean(-1,keepdims=True); r=np.linalg.norm(p-center,axis=-1,keepdims=True); q=center+r*circ[None,:,:]
        k=kap*z[i]*(za*zb).reshape(-1,1)*(2*np.pi/nt)*amp(p,q)**2
        Fq=np.prod(1-f(q),axis=-1); weights=k*Fq
        dh=basis(q).sum(-2)-basis(p).sum(-2); inv=max(inv,float(np.max(np.abs(dh[...,:3]))))
        D=dh.reshape(-1,DEG+1); C+=D.T@(weights.reshape(-1,1)*D)
        # Exact entropy production for a log-odds perturbation h=delta*sin(p).
        # X_u / X_f computed in stable ratios; Y_u/X_u=exp(delta*d_h) on shell.
        hp=np.sin(p); hq=np.sin(q); diff=hq.sum(-1)-hp.sum(-1)
        for l,eps in enumerate(es):
            up=expit(-p*p+eps*hp); uq=expit(-q*q+eps*hq)
            ratio=np.prod(up/f(p),axis=-1)*np.prod((1-uq)/(1-f(q)),axis=-1)
            production[l]+=np.sum(weights*ratio*np.expm1(eps*diff)*eps*diff)
            linear[l]+=np.sum(weights*diff**2)
    C=(C+C.T)/2; assert inv<1e-10; C[:3,:]=0;C[:,:3]=0
    eig=np.linalg.eigvalsh(C[3:,3:]); assert eig.min()>0
    coeff={str(deg):float(jvec[3:deg+1]@np.linalg.solve(C[3:deg+1,3:deg+1],jvec[3:deg+1])) for deg in [3,5,7,9]}
    return C,dict(nodes=n,angles=nt,invariant_residual=inv,heat_inverse_form=coeff,ritz_min=float(eig.min()),ritz_max=float(eig.max()),entropy_ratio=[float(x) for x in production/(np.array(es)**2*linear)])
conv=[]
for n,nt in [(12,96),(18,144),(26,192),(34,256)]:
    C,row=collision(n,nt);conv.append(row); print('quadrature',row,flush=True)
# Finite Hermite projection of the heat-mode diffusive envelope, rate-normalized.
scale=conv[-1]['ritz_max']; Cn=C/scale
speeds,E=np.linalg.eigh(V[:3,:3]); i=int(np.argmin(abs(speeds))); e=np.r_[E[:,i],np.zeros(DEG-2)]; j0=(V@e)[3:]
bheat=float(j0@np.linalg.solve(Cn[3:,3:],j0)); T=.5/bheat; target=float(np.exp(-bheat*T)); diffrows=[]
for k in [.1,.05,.025,.0125,.00625,.003125]:
    sol=expm(-(Cn+1j*k*(V-speeds[i]*np.eye(DEG+1)))*(T/k**2))@e
    corr=np.vdot(e,sol); diffrows.append(dict(k=k,correlation_real=float(corr.real),correlation_imag=float(corr.imag),error=float(abs(corr-target))))
assert diffrows[-1]['error']<diffrows[0]['error']; print('heat envelope',bheat,T,target,diffrows,flush=True)
# Exact Kubo-Mori identity and thermal Schur complement in an independent 4-level regulator.
rng=np.random.default_rng(20261202); H0=np.diag([0.,.3,1.1,2.]); R=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4)); W=(R+R.conj().T)/2; lam=.07; H=H0+lam*W
E,U=np.linalg.eigh(H); rho=np.exp(-E);rho/=rho.sum(); de=E[:,None]-E[None,:]; L=np.empty((4,4))
for n in range(4):
    for m in range(4):L[n,m]=rho[n] if n==m else (rho[m]-rho[n])/(E[n]-E[m])
def transformed(A):return (np.sqrt(L)*(U.conj().T@A@U)).reshape(-1)
Q0=np.diag([0.,1.,4.,-1.]);Q1=np.diag([1.,-2.,.2,3.]); rhoM=U@np.diag(rho)@U.conj().T
LA=np.diag((1j*de).reshape(-1)); errs=[]
for A in [Q0,Q1,W,H]:
    for B0 in [Q0,Q1,W,H]:
        lhs=np.vdot(transformed(A),LA@transformed(B0));rhs=1j*np.trace(rhoM@(A.conj().T@B0-B0@A.conj().T));errs.append(abs(lhs-rhs))
Z=np.stack([transformed(A-np.trace(rhoM@A)*np.eye(4)) for A in [H,Q0,Q1]],axis=1); P,_=np.linalg.qr(Z); Q=null_space(P.conj().T); PLP=P.conj().T@LA@P; D=Q.conj().T@LA@Q; BB=Q.conj().T@LA@P; z=.23
lhs=P.conj().T@np.linalg.solve(z*np.eye(16)-LA,P); rhs=np.linalg.inv(z*np.eye(3)-PLP+BB.conj().T@np.linalg.solve(z*np.eye(13)-D,BB))
kubo=dict(identity_max_error=float(max(errs)),PLP_norm=float(np.linalg.norm(PLP)),schur_error=float(np.linalg.norm(lhs-rhs)),min_hermitian_memory_eigenvalue=float(np.linalg.eigvalsh((BB.conj().T@np.linalg.solve(z*np.eye(13)-D,BB)+(BB.conj().T@np.linalg.solve(z*np.eye(13)-D,BB)).conj().T)/2).min()))
assert max(errs)<1e-12 and kubo['PLP_norm']<1e-12 and kubo['schur_error']<1e-12;print('Kubo',kubo,flush=True)
def savecsv(name,items):
    with (OUT/name).open('w',newline='') as f0:
        wrt=csv.DictWriter(f0,fieldnames=items[0].keys());wrt.writeheader();wrt.writerows(items)
savecsv('r07_inward_channels.csv',rows);savecsv('r07_heat_envelope.csv',diffrows)
result=dict(scope='floating-point diagnostics only',environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),parameters=dict(beta=beta,mu=mu,sigma=sig,degree=DEG),inward_channels=rows,full_line_quadrature=conv,heat_envelope=dict(rate_scale=scale,normalized_coefficient=bheat,T=T,target=target,rows=diffrows),kubo=kubo)
(OUT/'verification_r07.json').write_text(json.dumps(result,indent=2)+'\n')
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
fig,ax=plt.subplots(figsize=(6.3,3.1));ax.semilogx([r['p'] for r in rows],[r['min_amplitude'] for r in rows],'o-');ax.set(xlabel='Incoming high momentum',ylabel='Sampled minimum |A|');ax.grid(alpha=.2);fig.tight_layout();fig.savefig(FIG/'r07_inward.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(6.3,3.1));ax.loglog([r['k'] for r in diffrows],[r['error'] for r in diffrows],'o-');ax.set(xlabel='Spatial wave number',ylabel='Heat-mode envelope error');ax.grid(alpha=.2);fig.tight_layout();fig.savefig(FIG/'r07_heat.pdf');plt.close(fig)
print('R07 PASS',flush=True)
