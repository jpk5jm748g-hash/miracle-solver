#!/usr/bin/env python3
"""Independent V142 finite-graph identities and exactly-solvable harmonic checks.
No simulation of nonlinear long-time dynamics, no claim about g>0 Drude/DC/Fourier.
"""
import json, math
from pathlib import Path
import numpy as np
rng=np.random.default_rng(14220261025)
nchecks=0
max_errors={"incidence":0.0,"quartic_factor":0.0,"force_lower":0.0,"harmonic_lower":0.0,"spectral_abel":0.0}

def check(x,label):
 global nchecks
 nchecks+=1
 if not bool(x): raise AssertionError(f"V142 FAIL [{nchecks}] {label}")

def lattice(N,twisted):
 V=N**3
 def at(i,j,k):return (i*N+j)*N+k
 S=np.empty(V,dtype=np.int64); edges=[]
 for i in range(N):
  for j in range(N):
   for k in range(N):
    x=at(i,j,k)
    nxt=at(i+1,j,k) if i+1<N else at(0,(-j)%N if twisted else j,k)
    S[x]=nxt
    edges.extend([(x,nxt),(x,at(i,(j+1)%N,k)),(x,at(i,j,(k+1)%N))])
 return S,np.argsort(S),np.asarray(edges,dtype=np.int64)

summaries=[]
for N in range(3,13):
 for twisted in (False,True):
  S,Sinv,edges=lattice(N,twisted);V=N**3;ind=np.arange(V)
  check(np.unique(S).size==V,"true successor permutation")
  check(np.all(S[Sinv]==ind),"inverse successor")
  check(np.all(S!=Sinv),"site h_x distinct")
  deg=np.zeros(V,dtype=np.int64)
  np.add.at(deg,edges[:,0],1);np.add.at(deg,edges[:,1],1)
  check(np.all(deg==6),"degree six every physical site")
  for x in range(V):
   u,v=int(S[x]),int(Sinv[x])
   same_edge=np.count_nonzero(((edges[:,0]==u)&(edges[:,1]==v))|((edges[:,0]==v)&(edges[:,1]==u)))
   hDh=int(deg[u]+deg[v]+2*same_edge)
   d=7 if N==3 else 6
   check(hDh<=2*d,"local physical graph incidence bound")
   max_errors['incidence']=max(max_errors['incidence'],max(0.0,float(hDh-2*d)))
  for T,nu,Omega,g in [(1.,1.,1.,0.),(1.2,.8,1.3,.07),(.7,1.6,.5,1.9),(2.2,.5,.9,.2)]:
   C=nu**2+(7 if N==3 else 6)*(Omega**2+6*g*T/(nu**2+2*Omega**2))
   oldC=nu**2+12*Omega**2+72*g*T/(nu**2)
   m=T**2/(2*C)*(Omega**2+g*T/(2*C))**2
   oldm=T**2*Omega**4/(2*oldC)
   check(C<oldC and m>oldm and m>0,"strictly enhanced bound")
   for rep in range(28):
    u=rng.normal(size=V);u-=u.mean()
    r=u[S]-u
    a=r+r[Sinv]
    c=Omega**2*(r+r[Sinv])+g*(r**3+(r[Sinv])**3)
    cp=c-c.mean()
    X=float(np.dot(a,a))
    s=r;t=r[Sinv]
    lhs=float(np.dot(c,a))
    exact=float(np.dot(Omega**2+g*(s*s-s*t+t*t),a*a))
    max_errors['quartic_factor']=max(max_errors['quartic_factor'],abs(lhs-exact))
    check(abs(lhs-exact)<=2e-10*max(1,abs(exact)),"bondwise force factorization")
    check(np.all(s*s-s*t+t*t>=.25*a*a-1e-12),"quartic coefficient lower")
    check(np.sum(a*a*a*a)>=X*X/V-1e-10*max(1,X*X/V),"discrete Cauchy quartic")
    threshold=X*(Omega**2+g*X/(4*V))**2
    mgn= max(0.,threshold-np.dot(cp,cp))
    max_errors['force_lower']=max(max_errors['force_lower'],mgn)
    check(mgn<=3e-9*max(1,threshold),"projected nonlinear current mass pointwise")
  summaries.append({'N':N,'twisted':twisted,'local_d':(7 if N==3 else 6),'checks':'passed'})

# Exactly solved g=0 model: finite-dimensional true covariance T K^{-1}, no numerical Gibbs simulation.
for N in (3,4,5):
 for twisted in (False,True):
  S,Sinv,edges=lattice(N,twisted);V=N**3
  nu,Omega,T=1.1,0.75,1.4
  K=np.eye(V)*(nu**2)
  for x,y in edges:
   K[x,x]+=Omega**2;K[y,y]+=Omega**2;K[x,y]-=Omega**2;K[y,x]-=Omega**2
  A=np.zeros((V,V));A[np.arange(V),S]+=1.;A[np.arange(V),Sinv]-=1.
  Xa=T*np.trace(A @ np.linalg.solve(K,A.T))
  C=nu**2+(7 if N==3 else 6)*Omega**2
  check(Xa >= 2*V*T/C-1e-9,"exact harmonic Gibbs reverse covariance")
  m_exact=T*Omega**4*Xa/(4*V)
  m_theorem=T*T*Omega**4/(2*C)
  check(m_exact>=m_theorem-1e-10,"exact harmonic current mass lower")
  max_errors['harmonic_lower']=max(max_errors['harmonic_lower'],max(0,m_theorem-m_exact))

# Spectral Cauchy--Schwarz and finite band for arbitrary discrete even measures.
for rep in range(1800):
 omega=rng.normal(size=24)*rng.lognormal(mean=0,sigma=1)
 w=rng.lognormal(size=24)
 m=float(w.sum());D=float(w@ (omega**2))
 lower=m*rng.uniform(.01,.9);upper=D*rng.uniform(1.05,2.0)+1e-8
 eta=10.**rng.uniform(-5,4)
 K=float(np.sum(w*eta/(eta*eta+omega*omega)))
 KL=eta*lower*lower/(eta*eta*lower+upper)
 check(K>=KL-1e-10*max(1,K),"positive-measure Abel bound")
 max_errors['spectral_abel']=max(max_errors['spectral_abel'],max(0.,KL-K))
 R=math.sqrt(2*upper/lower)
 inside=float(w[np.abs(omega)<=R].sum())
 check(inside>=lower/2-1e-9,"second-moment band mass")

out={"version":"V142","total_checks":nchecks,"exactness":"Exact graph combinatorics, pointwise force algebra, exactly solved harmonic covariance, generic positive-measure inequalities; not a nonlinear long-time experiment.","graphs":["periodic T3","site-reflected seam"],"N_tested":list(range(3,13)),"harmonic_exact_N":[3,4,5],"max_errors":max_errors,"status":{"local_bond_covariance":"proven analytically","nonlinear_current_mass":"proven analytically","positive_regulator_and_band":"proven analytically","fixed_g_drude_zero":"OPEN","finite_positive_DC":"OPEN","nonlinear_3D_Fourier":"OPEN"}}
Path(__file__).with_name('V142_VERIFICATION.json').write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n')
print(f"V142 PASS {nchecks} individual checks: 2 graphs, N=3..12, analytic harmonic N=3..5")
