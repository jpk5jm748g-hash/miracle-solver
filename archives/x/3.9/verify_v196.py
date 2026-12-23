#!/usr/bin/env python3
"""V196 exact-algebra/physical-graph spot checks, NOT a bulk transport proof.
Checks do not substitute for the Gibbs spectral and Brascamp--Lieb proofs.
"""
from itertools import product
from pathlib import Path
import json
import numpy as np
from scipy.linalg import expm
rng=np.random.default_rng(196)
checks=0

def verify(condition, label):
    global checks
    if not bool(condition): raise AssertionError(label)
    checks+=1

nu,omega,g,T=1.3,0.83,0.22,0.92
h=nu**2+12*omega**2+72*g*T/nu**2

def physical_graph(N, twisted):
    sites=list(product(range(N),repeat=3)); ix={s:i for i,s in enumerate(sites)}
    edges=[]; succ=[]
    for s in sites:
        i,a,c=s
        x=(0,(-a)%N,c) if (twisted and i==N-1) else ((i+1)%N,a,c)
        succ.append(ix[x]);edges.extend(((ix[s],ix[x]),(ix[s],ix[(i,(a+1)%N,c)]),(ix[s],ix[(i,a,(c+1)%N)])))
    return np.array(edges,dtype=int),np.array(succ,dtype=int)

def energy_force_hess(q,p,E):
    dx=q[E[:,1]]-q[E[:,0]]
    w=omega**2*dx+g*dx**3
    G=nu**2*q.copy()
    np.add.at(G,E[:,1],w); np.add.at(G,E[:,0],-w)
    D=omega**2+3*g*dx**2
    H=nu**2*np.eye(len(q))
    np.add.at(H,(E[:,0],E[:,0]),D)
    np.add.at(H,(E[:,1],E[:,1]),D)
    np.add.at(H,(E[:,0],E[:,1]),-D)
    np.add.at(H,(E[:,1],E[:,0]),-D)
    ener=float(.5*np.dot(p,p)+.5*nu**2*np.dot(q,q)+.5*omega**2*np.sum(dx**2)+.25*g*np.sum(dx**4))
    return ener,G,H

def heat_current(q,p,E,S):
    dx=q[S]-q
    return -.5/np.sqrt(len(q))*np.sum((p+p[S])*(omega**2*dx+g*dx**3))

# Real physical (non-harmonic) graphs, Hessians, symmetry, true trajectories.
for N in (3,4):
 for twisted in (False,True):
    E,S=physical_graph(N,twisted);V=N**3
    verify(len(E)==3*V,'3V physical bonds')
    verify(sorted(np.bincount(E[:,0],minlength=V))==[3]*V,'all physical outdegree three')
    degrees=np.bincount(E[:,0],minlength=V)+np.bincount(E[:,1],minlength=V)
    verify(np.array_equal(degrees,np.full(V,6)),'six bonds per site')
    B=np.zeros((3*V,V));B[np.arange(3*V),E[:,1]]=1;B[np.arange(3*V),E[:,0]]=-1
    lap=B.T@B
    verify(np.allclose(lap,lap.T),'graph Laplacian symmetry')
    verify(float(np.linalg.eigvalsh(lap)[-1])<=12+1e-10,'degree six laplacian bound')
    Kh=nu**2*np.eye(V)+omega**2*lap
    verify(np.linalg.eigvalsh(Kh)[0]>=nu**2-1e-10,'harmonic pinning lower bound')
    verify(np.linalg.eigvalsh(Kh)[-1]<=h+1e-10,'harmonic physical stiffness upper bound')
    for trial in range(50):
        q=rng.normal(0,.35,size=V);p=rng.normal(0,.4,size=V)
        e,G,H=energy_force_hess(q,p,E)
        em,Gm,Hm=energy_force_hess(-q,-p,E)
        verify(np.isclose(em,e,rtol=1e-12),'canonical inversion Hamiltonian')
        verify(np.allclose(Gm,-G,rtol=1e-12,atol=1e-12),'odd actual force')
        verify(np.allclose(Hm,H,rtol=1e-12,atol=1e-12),'even actual Hessian')
        verify(float(np.linalg.eigvalsh(H)[0])>=nu**2-1e-10,'pointwise strict Hessian')
        J=heat_current(q,p,E,S)
        verify(np.isclose(J,heat_current(-q,-p,E,S),rtol=1e-11,atol=1e-12),'physical current is simultaneous-inversion even')
        a=rng.normal(size=V);a/=np.linalg.norm(a)
        verify(abs(float(a@H@a)-(nu**2+np.sum((omega**2+3*g*(B@q)**2)*(B@a)**2)))<1e-9,'physical Hessian edge quadratic form')
        eps=1.e-5
        Gplus=energy_force_hess(q+eps*a,p,E)[1]
        Gminus=energy_force_hess(q-eps*a,p,E)[1]
        verify(np.allclose((Gplus-Gminus)/(2*eps),H@a,rtol=1e-7,atol=1e-8),'true quartic Hessian differentiation')
        # Reversible Verlet flow preserves *canonical inversion* to numerical precision.
        dt=.002
        p1=p-.5*dt*G;q1=q+dt*p1;G1=energy_force_hess(q1,p1,E)[1];p1=p1-.5*dt*G1
        mp=-p-.5*dt*Gm;mq=-q+dt*mp;mg=energy_force_hess(mq,mp,E)[1];mp=mp-.5*dt*mg
        verify(np.allclose(mq,-q1,atol=1e-11) and np.allclose(mp,-p1,atol=1e-11),'actual true-Hamiltonian flow inversion parity')
    # Completely solvable harmonic reference, NOT a surrogate physical proof.
    lam,U=np.linalg.eigh(Kh)
    root=(U*np.sqrt(lam))@U.T
    L=np.block([[np.zeros((V,V)),root],[-root,np.zeros((V,V))]])
    P=np.zeros((2*V,2*V));P[V:,V:]=np.eye(V)
    verify(np.allclose(L,-L.T,atol=1e-12),'harmonic Koopman skew generator')
    verify(np.max(np.abs(L@L.T-L.T@L))<1e-10,'harmonic normality')
    for r in (.025,.11,.3,1.4,3.7):
        M=np.linalg.inv(r*np.eye(2*V)-L)[V:,V:]
        Sigma=Kh/r
        Sr=T*np.linalg.inv(r*r*np.eye(V)+Kh)
        verify(np.allclose(M,np.linalg.inv(r*np.eye(V)+Sigma),atol=1e-10),'exact full momentum Mori Schur')
        verify(np.allclose(Sigma,T/r*np.linalg.inv(Sr)-r*np.eye(V),atol=1e-9),'exact momentum spectral Gram inverse')
        verify(np.linalg.eigvalsh(r*Sigma)[0]>=nu**2-1e-10,'reference low frequency stiffness')
        verify(np.linalg.eigvalsh(r*Sigma)[-1]<=h+1e-10,'reference upper stiffness')
        verify(np.linalg.eigvalsh(Sr)[0]>=T/(r*r+h)-1e-10,'Gram spectral lower')
        verify(np.linalg.eigvalsh(Sr)[-1]<=T/nu**2+1e-10,'Gram BL upper')

# General two-parity Hamiltonian Koopman blocks: projected odd sector
# contains momentum and remaining odd states; entire generator flips parity.
for trial in range(350):
    k=int(rng.integers(1,5));n_even=int(rng.integers(k+1,k+6));n_odd=int(rng.integers(1,6))
    C0=rng.normal(size=(n_even,k));B=rng.normal(size=(n_odd,n_even))
    L=np.block([[np.zeros((k,k)),-C0.T,np.zeros((k,n_odd))],
                [C0,np.zeros((n_even,n_even)),-B.T],
                [np.zeros((n_odd,k)),B,np.zeros((n_odd,n_odd))]])
    eps_parity=np.diag(np.r_[-np.ones(k),np.ones(n_even),-np.ones(n_odd)])
    verify(np.allclose(L,-L.T,atol=1e-12),'parity-resolved generator skew')
    verify(np.allclose(eps_parity@L@eps_parity,-L),'time-reversal parity')
    C=L[k:,:k];D=L[k:,k:]
    for r in (.03,.3,2.,7.):
        Sig=C.T@np.linalg.solve(r*np.eye(len(D))-D,C)
        Sig0=r*C.T@np.linalg.solve(r*r*np.eye(len(D))-D@D,C)
        M=np.linalg.inv(r*np.eye(len(L))-L)[:k,:k]
        verify(np.allclose(Sig,Sig0,atol=4e-10),'exact positive real Mori under time reversal')
        verify(np.allclose(Sig,Sig.T,atol=4e-10),'symmetric real momentum memory')
        verify(np.linalg.eigvalsh(Sig)[0]>-1e-9,'passive momentum matrix')
        verify(np.allclose(M,np.linalg.inv(r*np.eye(k)+Sig),atol=4e-10),'unregularized Schur complement')
        verify(np.allclose(M,M.T,atol=4e-10),'real Laplace momentum covariance')
        # Opposite simultaneous-inversion sectors have zero overlap even after evolution.
        for z in (0.05,.2):
            evolved=expm(z*L)
            verify(np.allclose(eps_parity@evolved@eps_parity,expm(-z*L),atol=1e-10),
                   'Hamiltonian time-reversal Koopman identity')

report={"version":"V196","date_kst":"2026-11-24","checks":checks,
        "parameters":{"nu":nu,"Omega":omega,"g":g,"T":T},"h_g":h,
        "physical_original_graphs":["T3_N3","Mobius_N3","T3_N4","Mobius_N4"],
        "scope":"Exact physical quartic gradients/Hessians and inversion, 3D complete bond graphs; independent skew parity block/matrix tests; harmonic case only an algebraic benchmark. Gibbs spectral and Brascamp-Lieb conclusions follow from written proofs, not these tests.",
        "full_current_Drude_zero":"NOT CLOSED","status":"PASS"}
Path(__file__).with_name('V196_VERIFICATION.json').write_text(json.dumps(report,indent=2))
print(json.dumps(report,indent=2))
