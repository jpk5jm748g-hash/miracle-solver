#!/usr/bin/env python3
"""V141 finite-graph algebraic checks and exactly solvable harmonic benchmark.
No Gibbs large-time mixing, DC, or Fourier-law simulation is being claimed.
"""
import json, math
from pathlib import Path
import numpy as np
from numpy.linalg import norm
rng = np.random.default_rng(14120261024)
checks=0
max_errors={'monotonicity_negative_part':0.,'projected_force_negative_part':0.,'trace_identity':0.,'harmonic_lower_negative_part':0.,'commutation_zero_mean':0.}

def verify(ok,why):
 global checks
 checks+=1
 if not bool(ok):
  raise AssertionError(f'FAIL: {why}')

def lattice(N,twisted):
 V=N**3
 def ix(i,j,k):return (i*N+j)*N+k
 S=np.empty(V,dtype=np.int64);edges=[]
 for i in range(N):
  for j in range(N):
   for k in range(N):
    x=ix(i,j,k)
    next_long=ix(i+1,j,k) if i+1<N else ix(0,(-j)%N if twisted else j,k)
    S[x]=next_long
    edges.extend([(x,next_long),(x,ix(i,(j+1)%N,k)),(x,ix(i,j,(k+1)%N))])
 return S,np.argsort(S),np.array(edges,dtype=np.int64)

summary=[]
for N in range(3,10):
 for twisted in [False,True]:
  S,Sinv,edges=lattice(N,twisted)
  V=N**3
  verify(np.array_equal(S[Sinv],np.arange(V)),'S is permutation')
  verify(np.all(S[S]!=np.arange(V)),'No longitudinal 2-cycle')
  # A u = u[S]-u[Sinv]; trace(A A^T) = sum_x 2 if Sx != S^-1x.
  trAA=2*V-2*np.count_nonzero(S[S]==np.arange(V))
  verify(trAA==2*V,'Tr AA*=2V')
  for nu,Omega,T in [(1.,1.,1.),(.7,1.4,.8),(2.,.3,1.6)]:
   for g in [0.,.01,.15,1.,7.]:
    C=nu**2+12*Omega**2+72*g*T/nu**2
    mstar=T*T*Omega**4/(2*C)
    for trial in range(12):
     u=rng.normal(size=V);u-=u.mean()
     rr=u[S]-u
     w=Omega**2*rr+g*rr**3
     c=w+w[Sinv]
     a=rr+rr[Sinv]
     verify(abs(np.sum(a))<1e-9*V,'a is relative')
     b=rr[Sinv]
     exact=np.sum((Omega**2+g*(rr**2-rr*b+b**2))*a**2)
     lhs=np.dot(c,a)
     verify(np.isclose(exact,lhs,rtol=1e-12,atol=1e-10*V),'c-a exact pairing')
     violation=max(0.,Omega**2*np.dot(a,a)-lhs)
     max_errors['monotonicity_negative_part']=max(max_errors['monotonicity_negative_part'],violation)
     verify(violation<1e-8*max(1,np.dot(a,a)),'strong force monotonicity')
     cp=c-c.mean()
     violation=max(0.,Omega**4*np.dot(a,a)-np.dot(cp,cp))
     max_errors['projected_force_negative_part']=max(max_errors['projected_force_negative_part'],violation)
     verify(violation<1e-8*max(1,np.dot(a,a)),'relative current conditional variance dominance')
    summary.append({'N':N,'twisted':twisted,'nu':nu,'Omega':Omega,'T':T,'g':g,'C':C,'mstar':mstar})

# Direct harmonic Gibbs covariance calculation with exact inverse of K, moderate sizes.
# Use K=nu^2 I + Omega^2 D_Y^T D_Y, q Gaussian covariance=T K^-1;
# A=S-S^-1, jrel variance = (T Omega^4/(4V))*E||Aq||^2.
for N in [3,4,5]:
 for twisted in [False,True]:
  S,Sinv,edges=lattice(N,twisted)
  V=N**3
  K=np.eye(V)*1.5**2
  Omega=0.9;T=1.2;nu=1.5
  for x,y in edges:
   K[x,x]+=Omega**2
   K[y,y]+=Omega**2
   K[x,y]-=Omega**2
   K[y,x]-=Omega**2
  A=np.zeros((V,V))
  A[np.arange(V),S]+=1.
  A[np.arange(V),Sinv]-=1.
  B=np.linalg.solve(K,A.T)
  exact_mean_a2=T*np.trace(A@B)
  C=nu**2+12*Omega**2
  verify(exact_mean_a2>=(2*V*T/C)*(1-1e-10),'harmonic relative covariance lower')
  exactly=T*Omega**4/(4*V)*exact_mean_a2
  mstar=T*T*Omega**4/(2*C)
  verify(exactly>mstar,'harmonic spectral mass lower')
  max_errors['harmonic_lower_negative_part']=max(max_errors['harmonic_lower_negative_part'],max(0,mstar-exactly))
  summary.append({'N':N,'twisted':twisted,'harmonic_exact_variance':exactly,'harmonic_lower':mstar})

# Generic positive spectral measures: uniform m0>=mstar and m2<=Dstar certify
# finite spectral-band and all-regulator bounds (independent of Hamiltonian).
for j in range(1000):
 freqs=rng.normal(size=15)*rng.lognormal(0,1)
 masses=rng.lognormal(0,1,size=15)
 m=sum(masses);D=np.dot(masses,freqs**2)
 mstar=m*rng.uniform(.02,.99)
 Dstar=D*rng.uniform(1.01,4.0)+1e-6
 eta=10**rng.uniform(-4,3)
 K=np.dot(masses,eta/(eta**2+freqs**2))
 verify(K>=eta*mstar*mstar/(eta*eta*mstar+Dstar)-1e-11,'uniform Abel Jensen')
 R=math.sqrt(2*Dstar/mstar)
 within=sum(masses[abs(freqs)<=R]);verify(within>=mstar/2-1e-11,'finite-band spectral mass')

out={'version':'V141','scope':'finite-graph algebra, exact harmonic covariance, and generic spectral moment implications; NOT a nonlinear long-time simulation','total_checks':checks,'graph_sizes':list(range(3,10)),'graphs':['periodic T3','site-reflected Mobius seam'],'max_roundoff':max_errors,'parameter_cases':len(summary),'new_theorem':'Uniform relative-current spectral-mass msharp = T^2 Omega^4 / [2(nu^2+12 Omega^2+72 g T/nu^2)] independent of N. Analytically proved in V141_ADDlTION.tex.', 'limits':{'fixed_g_Drude_zero':'OPEN','DC_finite_positive':'OPEN','nonlinear_3D_Fourier':'OPEN'}}
Path(__file__).with_name('V141_VERIFICATION.json').write_text(json.dumps(out,ensure_ascii=False,indent=2))
print(f'PASS {checks} local checks; harmonic solved sizes N=3,4,5 both graphs')
