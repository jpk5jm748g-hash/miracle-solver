#!/usr/bin/env python3
"""V144: original-graph exact Gaussian-Wick first quartic-coupling derivative.
Numerical regression supports (does NOT replace) analytic proofs.
"""
import json
import numpy as np
from pathlib import Path

checks=0
sample_results=[]

def check(v,desc):
 global checks
 checks+=1
 if not bool(v):raise AssertionError(f'#{checks}: {desc}')

def lattice(N,twisted):
 def at(i,j,k):return ((i%N)*N+(j%N))*N+(k%N)
 V=N**3; successor=np.empty(V,dtype=int); edges=[]
 for i in range(N):
  for j in range(N):
   for k in range(N):
    x=at(i,j,k)
    successor[x]=at(i+1,j,k) if i+1<N else at(0,-j if twisted else j,k)
    edges.extend([(x,int(successor[x])),(x,at(i,j+1,k)),(x,at(i,j,k+1))])
 D=np.zeros((len(edges),V))
 for e,(x,y) in enumerate(edges):D[e,x]=-1;D[e,y]=1
 S=np.zeros((V,V));S[np.arange(V),successor]=1
 return D,S

def calc(N,tw,nu,om,T):
 V=N**3;D,S=lattice(N,tw)
 R=S-np.eye(V); B=np.eye(V)+S.T; A=S-S.T
 K=nu**2*np.eye(V)+om**2*D.T@D
 C=T*np.linalg.inv(K)
 vlong=np.einsum('ij,ij->i',R@C,R)
 vphysical=np.einsum('ij,ij->i',D@C,D)
 H=B.T@A@C@R.T
 first=2*np.dot(vlong,np.diag(H))
 second=om**2/T*np.sum(vphysical*np.einsum('ij,ij->i',D@C@A.T,D@C@A.T))
 direct=3*T*om**2/(4*V)*(first-second)
 Q=3*T*om**2/(4*V)
 check(np.max(np.abs(B@R-A))<1e-10,'original current B R = S - S^-1')
 check(np.max(np.abs(K@S-S@K))<1e-8,'harmonic stiffness commutes with actual successor')
 check(np.min(vlong)>0 and np.min(vphysical)>0,'strictly positive harmonic bond variances')
 if nu**2+2*om**2+4*nu**2*om**2/(nu**2+om**2)>6*om**2:
  gamma=nu**2+2*om**2+4*nu**2*om**2/(nu**2+om**2)
  bound=6*T**3*om**2/(nu**2+12*om**2)**2*(1-6*om**2/gamma)
  check(direct>0 and direct>=bound-1e-12,'both-topology nine-edge strict susceptibility lower bound')
 if not tw:
  check(np.ptp(vphysical)<1e-10 and np.ptp(vlong)<1e-10,'periodic all-edge variance uniform')
  v=vphysical[0]
  check(abs(v-vlong[0])<1e-10,'same physical longitudinal and transverse covariance')
  closed=Q*v*(np.trace(A@C@A.T)+(nu**2/T)*np.trace(A@C@C@A.T))
  lower=3*T**3*om**2/(nu**2+12*om**2)**2
  check(abs(direct-closed)<1e-8*max(1,abs(closed)),'exact Wick-to-trace cancellation')
  check(closed>0 and closed>=lower-1e-12,'positive and volume-independent lower bound')
 else:
  closed=None;lower=None
 return dict(N=N,graph='twisted' if tw else 'periodic',nu=nu,Omega=om,T=T,Mprime=direct,
             harmonic_bond_variance_min=float(min(vphysical)),harmonic_bond_variance_max=float(max(vphysical)),
             periodic_closed=closed, periodic_lower=lower), (D,S,R,B,A,K,C)

for N in (3,4,5,6):
 for tw in (False,True):
  for nu,om,T in ((1.,1.,1.),(.2,1.,1.),(3.,1.,2.),(1.,.1,2.),(.3,2.,.5)):
   res,mat=calc(N,tw,nu,om,T); sample_results.append(res)

# Independent random-Gaussian sampling validates the all-graph covariance Wick identity
# and its finite-difference Gibbs reweighting formula for original N=3 graphs.
rng=np.random.default_rng(14420261026)
mc=[]
for tw in (False,True):
 N=3;T=nu=om=1.; V=N**3
 exact,(D,S,R,B,A,K,C)=calc(N,tw,nu,om,T)
 L=np.linalg.cholesky(C)
 total=np.zeros(5)
 total2=np.zeros(3)
 number=0;delta=.001
 for batch in range(48):
  size=10000
  z=L@rng.normal(size=(V,size));r=R@z; cb=om**2*(A@z)
  c1=B@(r**3)
  f0=np.sum(cb**2,axis=0)
  fprime=2*np.sum(cb*c1,axis=0)
  P4=.25*np.sum((D@z)**4,axis=0)
  weights=np.exp(-delta*P4/T)
  fg=np.sum((cb+delta*c1)**2,axis=0)
  total+=np.array([f0.sum(),fprime.sum(),P4.sum(),(f0*P4).sum(),weights.sum()])
  total2+=np.array([(fg*weights).sum(),0.,(fprime-(f0*P4/T)).sum()])
  number+=size
 f0,fprime,P4,fp4,W=total/number
 empirical=T/(4*V)*(fprime-(fp4-f0*P4)/T)
 at_delta=T/(4*V)*(total2[0]/total[4])
 at_zero=T/(4*V)*f0
 finite_diff=(at_delta-at_zero)/delta
 check(abs(empirical-exact['Mprime'])<.008,'Monte Carlo Wick/Gibbs-score derivative agrees within test tolerance')
 check(abs(finite_diff-exact['Mprime'])<.008,'Monte Carlo g=0 and g=.001 finite difference agrees')
 mc.append(dict(graph=exact['graph'],samples=number,analytical=exact['Mprime'],MC_derivative=float(empirical),finite_difference=float(finite_diff)))

report=dict(version='V144', checks_passed=checks, original_graphs=['periodic T3','site-reflected seam'],
            N_checked=[3,4,5,6], positive_susceptibility_proven='periodic all parameters, both topologies if Gamma9>6Omega2',
            twist_susceptibility='exact formula both graphs; analytic positive in stated strong-pinning regime; remaining range numerical only',
            numerical_cases=sample_results, independent_Monte_Carlo=mc,
            open=['positive-g bulk Drude zero','positive finite DC coefficient','nonlinear 3D Fourier hydrodynamics'],
            warning='No spatially uniform g-neighborhood and no low-frequency/DC conclusion are certified.')
Path(__file__).with_name('V144_VERIFICATION.json').write_text(json.dumps(report,indent=2)+'\n')
print('V144 checks passed:',checks)
print('Independent Monte Carlo:',mc)
