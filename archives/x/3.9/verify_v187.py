#!/usr/bin/env python3
"""Independent finite-graph parity and parity-respecting spectral tests.
The tests do not establish D_g=0, DC convergence, or hydrodynamics.
"""
from pathlib import Path
import json, math
import numpy as np
from scipy.linalg import eigh,expm
from scipy.integrate import solve_ivp
rng=np.random.default_rng(20261117)
checks=0
max_err=0.0

def check(a,b,atol=2e-10,rtol=2e-10):
    global checks,max_err
    err=float(np.max(np.abs(np.asarray(a)-np.asarray(b))))
    max_err=max(max_err,err)
    if not np.allclose(a,b,atol=atol,rtol=rtol):
        raise AssertionError((a,b,err))
    checks+=1

def geometry(N,twisted):
    V=N**3
    def idx(x,y,z):return (x*N+y)*N+z
    S=np.empty(V,dtype=int);R=np.empty(V,dtype=int)
    edges=set()
    for x in range(N):
        for y in range(N):
            for z in range(N):
                u=idx(x,y,z)
                S[u]=idx((x+1)%N,(-y)%N if twisted and x==N-1 else y,z)
                R[u]=idx(N-1-x,y,z)
                edges.add(tuple(sorted((u,S[u]))))
                edges.add(tuple(sorted((u,idx(x,(y+1)%N,z)))))
                edges.add(tuple(sorted((u,idx(x,y,(z+1)%N)))))
    e=np.asarray(sorted(edges),dtype=int)
    assert len(e)==3*V
    Sinv=np.argsort(S)
    assert np.array_equal(R[R],np.arange(V))
    assert np.array_equal(R[S[R]],Sinv)
    assert {tuple(sorted((R[u],R[v]))) for u,v in e}==set(map(tuple,e))
    return S,R,e

def physical_observables(q,p,S,omega,g):
    V=len(q);delta=q[S]-q
    W=omega**2*delta+g*delta**3
    jb=-np.dot(p+p[S],W)/(2*np.sqrt(V))
    b=float(np.sum((omega**2/2)*delta**2+(g/4)*delta**4)/(2*np.sqrt(V)))
    Lb=float(np.dot(p[S]-p,W)/(2*np.sqrt(V)))
    return jb,b,Lb

def hamiltonian(q,p,e,nu,omega,g):
    d=q[e[:,1]]-q[e[:,0]]
    return float((p@p+nu**2*(q@q))/2+np.sum(omega**2*d**2/2+g*d**4/4))

def vector_field(z,e,nu,omega,g):
    V=len(z)//2
    q=z[:V];p=z[V:]
    d=q[e[:,1]]-q[e[:,0]]
    W=omega**2*d+g*d**3
    force=-nu**2*q.copy()
    np.add.at(force,e[:,0],W)
    np.add.at(force,e[:,1],-W)
    return np.r_[p,force]

for N in range(3,9):
 for twisted in (False,True):
    S,R,e=geometry(N,twisted)
    checks+=4
    for g in (0.0,0.07,0.41,1.3):
     omega=1.3;nu=0.8
     for trial in range(10):
      q=rng.normal(size=N**3)*0.35
      p=rng.normal(size=N**3)*0.7
      j,b,lb=physical_observables(q,p,S,omega,g)
      jr,br,lbr=physical_observables(q[R],p[R],S,omega,g)
      check(jr,-j);check(br,b);check(lbr,lb)
      check(hamiltonian(q,p,e,nu,omega,g),hamiltonian(q[R],p[R],e,nu,omega,g))
      F=vector_field(np.r_[q,p],e,nu,omega,g)
      FR=vector_field(np.r_[q[R],p[R]],e,nu,omega,g)
      check(FR,F[np.r_[R,R+len(q)]])
    # Verify equivariant actual nonlinear flow by an ODE trajectory (one for each geometry/coupling, N<=4).
    if N<=4 and g in (0.07,0.41):
      q=rng.normal(size=N**3)*0.23;p=rng.normal(size=N**3)*0.23
      z=np.r_[q,p];zr=np.r_[q[R],p[R]]
      ts=np.array([0.0,0.2,0.7,1.0])
      f=lambda t,a:vector_field(a,e,nu,omega,g)
      sol=solve_ivp(f,(0,1.0),z,method='DOP853',rtol=1e-11,atol=1e-12,t_eval=ts)
      solr=solve_ivp(f,(0,1.0),zr,method='DOP853',rtol=1e-11,atol=1e-12,t_eval=ts)
      assert sol.success and solr.success
      for a,ar in zip(sol.y.T,solr.y.T):
        check(ar,a[np.r_[R,R+N**3]],atol=3e-9)
        j,b,lb=physical_observables(a[:N**3],a[N**3:],S,omega,g)
        jr,br,lbr=physical_observables(ar[:N**3],ar[N**3:],S,omega,g)
        check(jr,-j,atol=2e-9);check(br,b,atol=2e-9);check(lbr,lb,atol=2e-9)

# An exactly parity-equivariant finite Koopman-generator matrix; numerical spectral verification.
for neg,pos in ((3,4),(4,5),(7,6)):
  d=neg+pos
  for trial in range(20):
    Z1=rng.normal(size=(neg,neg));Z2=rng.normal(size=(pos,pos))
    L=np.zeros((d,d));L[:neg,:neg]=(Z1-Z1.T)/2;L[neg:,neg:]=(Z2-Z2.T)/2
    j=np.r_[rng.normal(size=neg),np.zeros(pos)]
    b=np.r_[np.zeros(neg),rng.normal(size=pos)]
    lb=L@b
    H=1j*L;vals,Q=eigh(H)
    rhoj=np.abs(Q.conj().T@j)**2
    rhob=np.abs(Q.conj().T@b)**2
    rholb=np.abs(Q.conj().T@lb)**2
    check(rholb,vals**2*rhob)
    for theta in (-1.3,0.0,0.7,2.0):
      jt=j+theta*lb
      rhojt=np.abs(Q.conj().T@jt)**2
      check(rhojt,rhoj+theta**2*rholb)
      for r in (0.03,0.1,0.7,2.0):
        mask=np.abs(vals)<=r
        check(np.sum(rhojt[mask]),np.sum(rhoj[mask])+theta**2*np.sum((vals[mask]**2)*rhob[mask]))
        k0=float(np.sum(r/(r*r+vals**2)*rhoj))
        kt=float(np.sum(r/(r*r+vals**2)*rhojt))
        kb=float(np.sum(r/(r*r+vals**2)*rhob))
        check(kt-k0,theta**2*r*(np.dot(b,b)-r*kb))
        assert -1e-10 <=kt-k0<=theta**2*r*np.dot(b,b)+1e-10
        checks+=1
      for t in (0.1,1.1,3.2):
        Ut=expm(t*L)
        # X_t is evaluated as a convergent absolutely integrated matrix power series.
        Xt=np.zeros(d); term=t*j.copy();Xt+=term
        for k in range(1,100):
          term=L@term*(t/(k+1))
          Xt+=term
          if np.linalg.norm(term)<1e-14:break
        shift=Ut@b-b
        Xtt=Xt+theta*shift
        check(Xtt@Xtt,Xt@Xt+theta**2*(shift@shift),atol=5e-9,rtol=5e-9)

obj={'status':'PASS','verification_scope':'finite 3D physical graphs and parity-preserving finite spectral generators',
     'tests':checks,'max_absolute_error':max_err,'N_values':list(range(3,9)),
     'geometries':['T^3','reflected Möbius'], 'couplings':[0.0,0.07,0.41,1.3],
     'claims_not_tested':['bulk D_g=0','positive finite DC','nonlinear N^2 Fourier hydrodynamics']}
Path('V187_VERIFICATION.json').write_text(json.dumps(obj,indent=2)+'\n')
print(json.dumps(obj,indent=2))
