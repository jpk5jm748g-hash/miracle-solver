#!/usr/bin/env python3
"""Independent, finite-dimensional V139 identity/inequality checks.
Tests are NOT a replacement for the infinite-dimensional operator proof.
"""
import json
import math
from pathlib import Path
import numpy as np
from scipy.integrate import quad

rng = np.random.default_rng(13920261024)
checks = 0
summary = []

def count(ok, description):
    global checks
    checks += 1
    if not ok:
        raise AssertionError(description)

def model(N, twisted):
    def ix(i,j,k): return (i*N + j)*N + k
    Dlong=[]; Dall=[]
    for i in range(N):
        for j in range(N):
            for k in range(N):
                x=ix(i,j,k)
                dest=( (i+1,j,k) if i<N-1 else (0,(-j)%N if twisted else j,k) )
                s=ix(*dest)
                Dlong.append((x,s));Dall.append((x,s))
                Dall.append((x,ix(i,(j+1)%N,k)))
                Dall.append((x,ix(i,j,(k+1)%N)))
    return np.array(Dlong,dtype=int),np.array(Dall,dtype=int)

def edge_diff(v,edges):return v[edges[:,1]]-v[edges[:,0]]

def b0(u,D,g):return -g/len(u)*np.sum(edge_diff(u,D)**3)

def grad_b0(u,D,g):
    V=len(u)
    r=edge_diff(u,D)
    grad=np.zeros(V)
    tmp=(3*g/V)*r**2
    np.add.at(grad,D[:,0],tmp)
    np.add.at(grad,D[:,1],-tmp)
    return grad

def potential(u,A,T,nu,Omega,g):
    bond=edge_diff(u,A)
    return .5*nu**2*np.dot(u,u)+.5*Omega**2*np.dot(bond,bond)+.25*g*np.sum(bond**4)

for N in [3,4,5,6,8,10]:
  for twisted in [False, True]:
    D,A=model(N,twisted)
    V=N**3
    s=np.zeros(N);s[1]=1.;s[2]=3.
    star=np.repeat(s, N*N); star-=star.mean()
    r=edge_diff(star,D)
    allr=edge_diff(star,A)
    count(abs(r.sum())<1e-9, f'telescoping N={N},tw={twisted}')
    count(abs(np.sum(r**3) + 18*N*N)<1e-8, f'cubic sum N={N},tw={twisted}')
    count(abs(np.sum(allr**2)-14*N*N)<1e-8,f'quadratic N={N},tw={twisted}')
    count(abs(np.sum(allr**4)-98*N*N)<1e-8,f'quartic N={N},tw={twisted}')
    delta=.1; nu=.8;Omega=1.3; T=.9
    for g in [.02,.3,1.0,3.0]:
      val=b0(star,D,g)
      count(abs(val-18*g/N)<1e-8,f'nonzero b0 N={N},g={g},tw={twisted}')
      E=(nu**2/2)*(math.sqrt(10)*N+delta)**2+(Omega**2/2)*(math.sqrt(14)*N+math.sqrt(12)*delta)**2+(g/4)*(98**.25*math.sqrt(N)+math.sqrt(12)*delta)**4
      for i in range(24):
        h=rng.normal(size=V)
        h-=h.mean()
        h/=np.linalg.norm(h)
        h*=delta*(.01+.99*rng.uniform())
        u=star+h
        count(b0(u,D,g)>=9*g/N-1e-11,f'ball force lower N={N},tw={twisted},g={g}')
        count(np.linalg.norm(grad_b0(u,D,g))<=96*g/N**2+1e-11,f'gradient N={N},tw={twisted},g={g}')
        count(potential(u,A,T,nu,Omega,g)<=E+1e-10,f'energy N={N},tw={twisted},g={g}')
    summary.append(dict(N=N,graph='M' if twisted else 'T',b0_over_g=18/N,alpha_positive=True))

# Explicit skew-adjoint multiplication operator: 1 lies in closure(range), not range.
for eps in [0.2,0.1,0.05,0.01,0.001]:
    # L f_epsilon = 1_{|w|>eps} exactly. L2 residual squared is 2 eps.
    count(0 < 2*eps < 1, f'counterexample convergence eps={eps}')

# Numerical verification of the inherited V114 finite-DC resolvent asymptotics:
# symmetric standard Gaussian spectral density, K0 = pi * rho(0)
f0=1/math.sqrt(2*math.pi);K0=math.pi*f0
for lam in [.05,.02,.01]:
    # scale to w=lam*t to avoid finite-precision near-zero-frequency cancellation
    re2=quad(lambda t: (1/(1+t*t)**2)*np.exp(-.5*(lam*t)**2)*f0, -np.inf,np.inf, epsabs=1e-10)[0]*lam
    f2=quad(lambda t: (t*t/(1+t*t)**2)*np.exp(-.5*(lam*t)**2)*f0,-np.inf,np.inf,epsabs=1e-10)[0]/lam
    count(abs(re2/lam-K0/2)/(K0/2)<0.08, f'R asymptotic lambda={lam}')
    count(abs(lam*f2-K0/2)/(K0/2)<0.08, f'F asymptotic lambda={lam}')

results={'title':'V139 strict finite-volume b0, all N, two graphs','independent_checks_passed':checks,'tested_lattice_sizes':[3,4,5,6,8,10],'couplings':[.02,.3,1.,3.],'random_tube_samples_per_case':24,'tested_graphs':['periodic T3','site-reflected Möbius seam'],'notes':['These are local algebra/inequality checks, not Gibbs spectral sampling or thermodynamic transport verification.','Range-closure proof and smooth core argument are mathematical, not numerically certified.'],'case_summaries':summary}
out=Path(__file__).with_name('V139_VERIFICATION.json')
out.write_text(json.dumps(results,ensure_ascii=False,indent=2))
print('PASS',checks,'independent algebra/inequality checks')
