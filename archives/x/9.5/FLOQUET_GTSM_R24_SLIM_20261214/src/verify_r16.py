#!/usr/bin/env python3
"""Floating point checks of R16 gap comparison, discontinuity and dephasing.
No numerical assertion of a uniform-in-size auxiliary gap is made."""
import json, math
from pathlib import Path
import numpy as np
from scipy.linalg import eigh, eigvalsh, expm
from itertools import product
from verify_r15 import op, vec, mat, ad, Hring, dissip_adj

ROOT=Path(__file__).resolve().parents[1]
gamma=.19

def certificate(n,beta):
    H=Hring(n); E,U=eigh(H); d=len(E); nu=E[:,None]-E[None,:]
    w=np.exp(-beta*(E-E.min())); w/=w.sum(); k=np.sqrt(w[:,None]*w[None,:]); g=np.broadcast_to(w,(d,d))
    kv=vec(k); sq=np.sqrt(kv); mu=vec(nu); mask=abs(mu[:,None]-mu[None,:])<1e-9
    def pauli(s):return U.conj().T@op(n,s)@U
    ps=[pauli({i:p}) for i in range(n) for p in (1,3)]
    def gram(A):
        T=ad(A)*sq[:,None]/sq[None,:]; return T.conj().T@T
    G=sum(gram(p) for p in ps)
    cells=[(i,n-1-i) for i in range(n//2)]
    Q=sum(gram(pauli({a:x,b:y})) for a,b in cells for x,y in product(range(4),repeat=2) if x or y)
    C=max(np.linalg.norm(A*np.exp(s*beta*nu/4),2) for A in ps for s in [-1,1]); C=max(1.,C)
    K=1+6*C*C+9*C**4+4*C**6
    cmp_min=float(eigvalsh(K*G-Q)[0]); assert cmp_min>-1e-7
    auxiliary_gap=float(eigvalsh(Q)[1]); secular=G*mask
    gap=gamma/2*float(eigvalsh(secular)[1]); bound=gamma*auxiliary_gap/(2*K); assert gap>=bound-1e-9
    rng=np.random.default_rng(16+n); B=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)); B/=np.linalg.norm(B)
    # Direct independent Bohr jump commutator and dissipator tests.
    D=np.zeros_like(B); energy=0.; station=np.zeros_like(B); sigma=np.diag(w)
    for A in ps:
        for f in np.unique(np.round(nu,10)):
            F=np.where(abs(nu-f)<1e-9,A,0)
            if np.linalg.norm(F)<1e-13: continue
            r=gamma*np.exp(-beta*f/2); Cmt=F@B-B@F; energy+=r/2*np.sum(g*abs(Cmt)**2)
            FF=F.conj().T@F
            D+=r*(F.conj().T@B@F-(FF@B+B@FF)/2)
            station+=r*(F@sigma@F.conj().T-(FF@sigma+sigma@FF)/2)
    v=vec(B)*np.sqrt(vec(g)); e2=gamma/2*np.vdot(v,secular@v).real
    e3=-np.sum(g*B.conj()*D).real
    errs=[abs(energy-e2),abs(energy-e3),np.linalg.norm(station)]
    assert max(errs)<1e-9
    return dict(n=n,beta=beta,original_gap=gap,finite_auxiliary_gap=auxiliary_gap,local_modular_norm=C,word_comparison=K,finite_comparison_bound=bound,comparison_min_eigenvalue=cmp_min,dirichlet_errors=errs)

def discont(beta=.7):
    # Ising two-site example, exact grouped Bohr jumps; no near-degeneracy rounding used below.
    n=2; d=4; H=op(n,{0:3,1:3}); A=op(n,{0:1}); x=vec(A)
    out=[]
    for eps in (0.,1e-2,1e-4,1e-6):
        diag=eps*np.diag(H).real; nu=diag[:,None]-diag[None,:]; D=1j*ad(eps*H)
        for i in range(n):
            for p in (1,3):
                P=op(n,{i:p})
                for f in np.unique(nu):
                    F=np.where(nu==f,P,0); D+=gamma*np.exp(-beta*f/2)*dissip_adj(F)
        w=np.exp(-beta*diag);w/=w.sum(); rho=np.diag(w); t=1.3
        corr=np.trace(rho@A@mat(expm(t*D)@x,d))
        out.append(dict(epsilon=eps,correlation=float(corr.real),imag=float(corr.imag)))
    zero=np.exp(-2*gamma*1.3); split=np.exp(-4*gamma*1.3)
    assert abs(out[0]['correlation']-zero)<1e-12
    assert abs(out[-1]['correlation']-split)<1e-8
    return dict(beta=beta,time=1.3,rows=out,zero_limit=zero,split_limit=split)

def dephasing():
    H=Hring(3); E,U=eigh(H); d=len(E); rng=np.random.default_rng(20261128)
    psi=rng.normal(size=d)+1j*rng.normal(size=d);psi/=np.linalg.norm(psi); p=abs(psi)**2
    A=U.conj().T@op(3,{0:3})@U
    a=[]; f=[]
    for m in range(d):
        for n in range(d):
            if n!=m:
                a.append(psi[m].conj()*A[m,n]*psi[n]);f.append(E[m]-E[n])
    a=np.array(a);f=np.array(f); T=7.3; diff=f[:,None]-f[None,:]
    kernel=np.exp(1j*diff*T/2)*np.sinc(diff*T/(2*np.pi))
    exact=float(np.einsum('i,ij,j->',a,kernel,a.conj()).real)
    from scipy.integrate import quad
    quadval=quad(lambda t:abs(np.dot(a,np.exp(1j*f*t)))**2,0,T,epsabs=1e-11)[0]/T
    upper=float(np.sum(abs(a[:,None]*a[None,:])*np.minimum(1.,np.divide(2.,T*abs(diff),out=np.full_like(diff,np.inf),where=diff!=0))))
    assert abs(exact-quadval)<1e-9 and exact<=upper+1e-10
    return dict(T=T,finite_time_variance=exact,quadrature=quadval,absolute_kernel_bound=upper,effective_dimension=1/float(np.sum(p*p)))

def main():
    out={'gap':[certificate(n,b) for n,b in [(2,.7),(4,.25),(4,.7),(4,1.4)]], 'secular_discontinuity':discont(), 'isolated_dephasing':dephasing()}
    (ROOT/'results/verification_r16.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2));print('R16 PASS')
if __name__=='__main__': main()
