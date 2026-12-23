#!/usr/bin/env python3
"""Independent verification for R08 vacuum--single-excitation receiver theorem.
No Monte Carlo or learned parameters.  Matrix exponentials and broadcasting tests.
"""
from __future__ import annotations
import json
from pathlib import Path
import numpy as np
from numpy.linalg import eigvalsh
from scipy.linalg import expm
from scipy.optimize import brentq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

BASE=Path(__file__).resolve().parents[1]
OUT=BASE/'results'; FIG=BASE/'figures'
OUT.mkdir(exist_ok=True); FIG.mkdir(exist_ok=True)
checks=0
max_res=0.0

def record(err, tol=1e-11):
    global checks,max_res
    assert np.isfinite(err)
    checks+=1
    max_res=max(max_res,float(err))
    assert err<tol, f'failed {err} >= {tol}'

def N(p,c,rho):
    return np.array([[rho[0,0]+(1-p)*rho[1,1], c*rho[0,1]],
                     [np.conjugate(c)*rho[1,0], p*rho[1,1]]],complex)

def broadcast(p,c):
    """Isometry A(2) -> B1(2) x B2(2) x E(3)."""
    m=min(p,1-p)
    r= (c/np.sqrt(m)) if m>0 else 0
    assert abs(r)<=1+1e-12
    e0=np.array([1,0,0],complex)
    e1=np.array([np.conjugate(r),np.sqrt(max(0,1-abs(r)**2)),0],complex)
    # Want <e1|e0> = r, hence e1 first component conj(r).
    e_aux=np.array([0,0,1],complex)
    W=np.zeros((2,2,2,3),complex) # B1,B2,input,E
    W[0,0,0,:]=e0
    W[1,0,1,:]=np.sqrt(m)*e1
    W[0,1,1,:]=np.sqrt(m)*e1
    if p>=0.5: W[1,1,1,:]=np.sqrt(2*p-1)*e_aux
    else: W[0,0,1,:]=np.sqrt(1-2*p)*e_aux
    return W

def marginals(W,rho):
    # sigma[b1,b2,e; b1',b2',e'] = W rho W^dag
    # B1 marginal: sum b2,e; B2: sum b1,e
    b1=np.einsum('abie,ij,cbje->ac',W,rho,W.conj(),optimize=True)
    b2=np.einsum('abie,ij,acje->bc',W,rho,W.conj(),optimize=True)
    return b1,b2

def entropy(v):
    val=np.real_if_close(v)
    val=np.maximum(val,0)
    val=val[val>0]
    return float(-np.sum(val*np.log2(val)))

def ci_formula(p,c,q):
    z=abs(c)**2
    D=max(0.,(1-(1-p)*q)**2-4*(p-z)*q*(1-q))
    lam=np.array([(1-(1-p)*q+np.sqrt(D))/2,
                  (1-(1-p)*q-np.sqrt(D))/2,(1-p)*q])
    return entropy(np.array([1-p*q,p*q]))-entropy(lam)

def ci_direct(p,c,q):
    z=abs(c)**2
    K=[np.diag([1,c]), np.diag([0,np.sqrt(max(0,p-z))]),
       np.array([[0,np.sqrt(1-p)],[0,0]],complex)]
    rho=np.diag([1-q,q])
    env=np.array([[np.trace(ki@rho@kj.conj().T) for kj in K] for ki in K])
    out=sum((k@rho@k.conj().T for k in K),np.zeros((2,2),complex))
    return entropy(eigvalsh(out))-entropy(eigvalsh(env))

rng=np.random.default_rng(20261118)
# Exact two-output symmetric extension: constructive antidegradability proof.
for i in range(350):
    p=float(rng.uniform(0.0001,0.9999))
    z=float(rng.uniform(0,min(p,1-p)))
    phase=float(rng.uniform(-np.pi,np.pi))
    c=np.sqrt(z)*np.exp(1j*phase)
    W=broadcast(p,c)
    mat=W.transpose(0,1,3,2).reshape((4*3,2))
    record(np.linalg.norm(mat.conj().T@mat-np.eye(2)))
    vec=rng.normal(size=2)+1j*rng.normal(size=2)
    vec/=np.linalg.norm(vec)
    rho=np.outer(vec,vec.conj())
    s1,s2=marginals(W,rho)
    target=N(p,c,rho)
    record(np.linalg.norm(s1-target))
    record(np.linalg.norm(s2-target))

# Exact environment spectrum and coherent-information witness.
for i in range(450):
    p=float(rng.uniform(0.001,0.999))
    c=np.sqrt(p*rng.random())*np.exp(1j*float(rng.uniform(0,2*np.pi)))
    q=float(rng.uniform(1e-4,0.9999))
    record(abs(ci_direct(p,c,q)-ci_formula(p,c,q)))

# Threshold witness: positive above and nonpositive below (sampled finite q grid)
for p,z in [(0.80,0.25),(0.9,0.15),(0.55,0.5),(0.9,0.04),(0.65,0.20),(0.51,0.49)]:
    c=np.sqrt(z)
    qvals=np.logspace(-12,-2,21)
    values=np.array([ci_formula(p,c,float(q)) for q in qvals])
    if p+z>1+1e-6:
        record(max(0,1e-10-np.max(values)),tol=1e-10)
    elif p+z<1-1e-6:
        record(max(0.,np.max(values)),tol=1e-9)

# 3-site XY hopping, site-projector dephasing plus optional uniform loss.
def data_chain(t,gamma,kappa=0):
    h=np.array([[0,1,0],[1,0,1],[0,1,0]],complex)
    n=3
    # column-stacking Liouvillian: -i(I⊗h -h^T⊗I) + sum gamma(P⊗P - (I⊗P+P^T⊗I)/2)
    L=-1j*(np.kron(np.eye(n),h)-np.kron(h.T,np.eye(n)))
    for z in range(n):
        P=np.zeros((n,n),complex);P[z,z]=1
        L+=gamma*(np.kron(P.conj(),P)-0.5*(np.kron(np.eye(n),P)+np.kron(P.T,np.eye(n))))
    R0=np.zeros((n,n),complex);R0[0,0]=1
    out=expm(t*L)@R0.reshape((n*n,),order='F')
    rout=out.reshape((n,n),order='F')
    K=h-0.5j*gamma*np.eye(n)
    f=expm(-1j*K*t)[2,0]
    p=float(np.real(rout[2,2]))
    return np.exp(-kappa*t)*p, np.exp(-0.5*kappa*t)*f, p

T=float(np.pi/np.sqrt(2))
comparisons=[]
for gamma in [0,0.03,0.07,0.10,0.15,0.25,0.4,0.75,1.5,3.0]:
    p,c,p0=data_chain(T,gamma,0)
    s=p+abs(c)**2
    exact_c=np.exp(-gamma*T/2)*(-1+0j)
    record(abs(c-exact_c))
    assert p>=abs(c)**2-1e-12
    if gamma*T<0.5:
        record(max(0.,1-s),tol=1e-10)
    comparisons.append({'gamma':gamma,'t':T,'p':p,'abs_c2':abs(c)**2,'sum':s,
                        'Q_positive':bool(s>1),'coherent_information_q0p01':ci_formula(p,c,0.01)})

# Verify both channel and Choi PPT eigenvalue formula in 2x2 output samples.
for _ in range(80):
    p=float(rng.uniform(0,1));c=np.sqrt(p*rng.random())
    phi=np.array([1,0,0,1],complex)/np.sqrt(2)
    cm=np.outer(phi,phi.conj())
    J=np.zeros((4,4),complex)
    for i in range(2):
        for j in range(2):
            block=cm.reshape(2,2,2,2)[i,:,j,:]
            J[i*2:(i+1)*2,j*2:(j+1)*2]=N(p,c,block)
    pt=J.reshape(2,2,2,2).transpose(0,3,2,1).reshape(4,4)
    lam=(1-p-np.sqrt((1-p)**2+4*abs(c)**2))/4
    record(abs(eigvalsh(pt).min()-lam))

# Exact robust analytic sufficient inequality at PST with (gamma,kappa).
for gamma,kappa in [(0.02,0),(0.08,0),(0.1,0.02),(0.01,0.01)]:
    p,c,_=data_chain(T,gamma,kappa)
    lhs=np.exp(-kappa*T)*(1-gamma*T+np.exp(-gamma*T))
    record(max(0,lhs-(p+abs(c)**2)),tol=1e-10)

# Parameter phase diagram (p, |c|^2): total CP region z<=p; capacity Q>0 iff p+z>1.
P=np.linspace(0,1,401)
fig,ax=plt.subplots(figsize=(6.6,4.3))
ax.fill_between(P,0,P,alpha=0.13,label=r'physical $|c|^2\leq p$')
ax.fill_between(P, np.maximum(1-P,0),P, where=P>=0.5,alpha=0.30,
                label=r'positive unassisted $Q$')
ax.plot(P,P,'--',linewidth=1,label='CP ceiling')
ax.plot(P,1-P,linewidth=1.6,label='exact capacity boundary')
ax.set(xlim=(0,1),ylim=(0,1),xlabel=r'Receiver population $p$',ylabel=r'Coherence power $|c|^2$',
       title='R08 exact quantum-capacity positivity threshold')
ax.legend(fontsize=8,loc='upper left')
fig.tight_layout()
for ext in ['png','pdf']: fig.savefig(FIG/f'r08_capacity_phase.{ext}',dpi=200)
plt.close(fig)

gams=np.linspace(0,1.6,150)
S=[];PP=[];CC=[]
for g in gams:
    p,c,_=data_chain(T,float(g))
    PP.append(p);CC.append(abs(c)**2);S.append(p+abs(c)**2)
fig,ax=plt.subplots(figsize=(6.6,4.3))
ax.plot(gams,PP,label='receiver population p')
ax.plot(gams,CC,label='coherence power |c|^2')
ax.plot(gams,S,label='p + |c|^2')
ax.axhline(1,linestyle='--',label='positive capacity threshold')
root=brentq(lambda g: sum([data_chain(T,g)[0],abs(data_chain(T,g)[1])**2])-1,0,1.6)
ax.axvline(root,linestyle=':',label=f'threshold gamma={root:.5f}')
ax.set(xlabel=r'Onsite dephasing rate $\gamma$ (J=1)',ylabel='receiver-channel parameters',
       title='Three-site XY perfect-transfer time under Lindblad dephasing')
ax.legend(fontsize=8)
fig.tight_layout()
for ext in ['png','pdf']: fig.savefig(FIG/f'r08_noisy_pst.{ext}',dpi=200)
plt.close(fig)

results={'status':'PASS','checks':checks,'max_matrix_or_entropy_residual':max_res,
         'three_site_PST_time':T,'three_site_dephasing_capacity_threshold_gamma':root,
         'three_site_examples':comparisons,
         'scope':'Finite-dimensional exact channel structure; numerics are float64 cross-checks, not interval arithmetic.'}
(OUT/'r08_capacity_verification.json').write_text(json.dumps(results,indent=2),encoding='utf-8')
(OUT/'r08_capacity_verification.txt').write_text(f'R08 PASS; {checks} independent checks; max residual {max_res:.4e}\n'
   +f'3site gamma transition (numerically) = {root:.10f}; t_PST={T:.10f}\n')
print((OUT/'r08_capacity_verification.txt').read_text())
