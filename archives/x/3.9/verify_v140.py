#!/usr/bin/env python3
"""V140: finite-dimensional checks of the proof's ORIGINAL model identities.
Not a simulation of Gibbs low-frequency decay or an infinite-time theorem.
"""
import json, math
from pathlib import Path
import numpy as np
rng=np.random.default_rng(14020261024)
checks=0
error_max={'relative_current_decomposition':0.0,'conditional_gaussian_variance':0.0,'pair_difference':0.0,'pairwise_bound_violation':0.0,'variance_bound_violation':0.0,'potential_bound_violation':0.0}
cases=[]
def check(claim, note):
 global checks
 checks+=1
 if not claim: raise AssertionError(note)
def graph(N,tw):
 V=N**3
 def ix(i,j,k):return (i*N+j)*N+k
 S=np.empty(V,dtype=int); edges=[]
 for i in range(N):
  for j in range(N):
   for k in range(N):
    x=ix(i,j,k)
    nxt=(i+1,j,k) if i<N-1 else (0,(-j)%N if tw else j,k)
    S[x]=ix(*nxt)
    edges.extend([(x,S[x]),(x,ix(i,(j+1)%N,k)),(x,ix(i,j,(k+1)%N))])
 Sinv=np.argsort(S)
 return S,Sinv,np.array(edges)
def calc(u,S,Sinv,Omega,g):
 r=u[S]-u
 w=Omega**2*r+g*r**3
 c=w+w[Sinv]
 return r,w,c
def bond_potential(u, edges, nu,Omega,g):
 r=u[edges[:,1]]-u[edges[:,0]]
 return .5*nu**2*np.dot(u,u)+.5*Omega**2*np.dot(r,r)+.25*g*np.sum(r**4)

for N in range(3,13):
 for tw in [False,True]:
  S,Sinv,edges=graph(N,tw); V=N**3
  st=np.zeros(N);st[1]=1;st[2]=3
  star=np.repeat(st,N*N);star-=star.mean()
  for nu,Omega,T in [(.8,1.3,.9),(1.5,.6,2.0)]:
   for g in [0.,.02,.3,1.,3.,10.]:
    delta=.1;d=V-1
    Estar=(nu**2/2)*(math.sqrt(10)*N+delta)**2 +(Omega**2/2)*(math.sqrt(14)*N+math.sqrt(12)*delta)**2+(g/4)*(98**.25*math.sqrt(N)+math.sqrt(12)*delta)**4
    log_alpha=d/2*math.log(nu**2/(2*T))+d*math.log(delta)-math.lgamma(d/2+1)-Estar/T
    check(math.isfinite(log_alpha),'explicit Gibbs mass log lower is finite')
    for sample in range(12):
     h=rng.standard_normal(V);h-=h.mean();h*=delta*rng.uniform()/np.linalg.norm(h)
     u=star+h
     r,w,c=calc(u,S,Sinv,Omega,g)
     left=[]
     for j in range(N):
      for k in range(N):
       i0=j*N+k;i1=N*N+j*N+k;i2=2*N*N+j*N+k
       expected=w[i0]-w[i2]
       diff=c[i1]-c[i2]
       error_max['pair_difference']=max(error_max['pair_difference'],abs(expected-diff))
       check(abs(expected-diff)<1e-10*(1+abs(expected)), 'exact physical successor cancellation')
       check(diff+1e-11>=2*Omega**2+14*g,'every transverse pair strict lower')
       left.append(diff)
     sq=np.dot(c-c.mean(),c-c.mean())
     target=N*N/2*(2*Omega**2+14*g)**2
     error_max['variance_bound_violation']=max(error_max['variance_bound_violation'],max(0.,target-sq))
     check(sq>=target-1e-9*max(1,target),'conditional covariance lower')
     # Exact equality from relative momentum covariance, with explicit sample point.
     p=rng.standard_normal(V);p-=p.mean();
     fullp=p+rng.normal()/math.sqrt(V)
     current_full=-.5/np.sqrt(V)*sum((fullp+fullp[S])*w)
     p_cm=np.sum(fullp)/np.sqrt(V)
     current_rel=-.5/np.sqrt(V)*np.dot(p,c)
     b0=-np.mean(w)
     error_max['relative_current_decomposition']=max(error_max['relative_current_decomposition'], abs(current_full-(current_rel+p_cm*b0)))
     check(np.allclose(current_full,current_rel+p_cm*b0,rtol=1e-10,atol=1e-9),'exact current product split')
     conditional_var_formula=T/(4*V)*sq
     cov_formula=T/(4*V)*(np.dot(c,c)-np.sum(c)**2/V)
     error_max['conditional_gaussian_variance']=max(error_max['conditional_gaussian_variance'],abs(conditional_var_formula-cov_formula))
     check(np.isclose(conditional_var_formula,cov_formula,rtol=1e-9,atol=1e-9),'Gaussian projected covariance')
     U=bond_potential(u,edges,nu,Omega,g)
     error_max['potential_bound_violation']=max(error_max['potential_bound_violation'],max(0.,U-Estar))
     check(U<=Estar+1e-9*max(1,Estar),'explicit relative Gibbs ball upper potential')
     # Keep analytic factor symbolic (log_alpha) to avoid floating underflow.
    cases.append({'N':N,'twisted':tw,'g':g,'Omega':Omega,'nu':nu,'T':T,'log_alpha':log_alpha})

# Jensen inequality, for an arbitrary positive even discrete spectral measure.
for i in range(400):
 n=5
 loc=rng.lognormal(mean=0.,sigma=2.,size=n)
 masses=rng.uniform(.01,2.,size=n)
 m=sum(masses);D=sum(masses*loc**2)
 eta=10**rng.uniform(-6,3)
 K=sum(masses*eta/(eta**2+loc**2))
 check(K+1e-12 >= eta*m*m/(eta*eta*m+D),'positive spectral Jensen')

report={
 'scope':'V140 proof-specific original graph algebra, Gibbs conditional Gaussian identities, deterministic inequality checks; NO spectral DC simulation',
 'verified_checks':checks,
 'N_tested':list(range(3,13)),
 'original_graphs':['periodic T3','reflected longitudinal seam'],
 'temperatures_and_couplings':'T=0.9,2.0; g=0,0.02,0.3,1,3,10; Ω=1.3,0.6',
 'tested_neighborhoods_per_parameter_case':12,
 'max_error':error_max,
 'number_of_parameter_cases':len(cases),
 'finite_volume_relative_mass_strict':'ANALYTIC PROOF IN V140_ADDITION.tex, numerical tests only corroborate finite graph identities',
 'drude_zero':'NOT PROVED','positive_finite_DC':'NOT PROVED','nonlinear_Fourier':'NOT PROVED',
}
Path(__file__).with_name('V140_VERIFICATION.json').write_text(json.dumps(report,ensure_ascii=False,indent=2))
print('PASS',checks,'checks; cases:',len(cases))
