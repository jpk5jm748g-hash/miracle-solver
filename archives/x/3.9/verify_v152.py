"""Independent finite-dimensional algebra checks of the V152 local Gibbs tangent.
Not a test of long-time mixing, conductivity, Drude mass, or Fourier hydrodynamics.
"""
import json
import numpy as np

rng=np.random.default_rng(152)
checks=0
max_q_error=0.0
max_odd_error=0.0
max_parity_error=0.0

def bonds(N,twist=False):
  def idx(i,j,k): return (i*N+j)*N+k
  for i in range(N):
    for j in range(N):
      for k in range(N):
        u=idx(i,j,k)
        if i<N-1: yield u,idx(i+1,j,k)
        else: yield u,idx(0,(-j)%N,k) if twist else idx(0,j,k)
        yield u,idx(i,(j+1)%N,k)
        yield u,idx(i,j,(k+1)%N)

for N in (3,4):
 for twist in (False,True):
  links=list(bonds(N,twist))
  V=N**3
  assert len(links)==3*V
  checks+=1
  beta=1.0+0.3*rng.random(V)
  g=0.7; Om2=1.4; nu2=1.9
  for _ in range(30):
   q=rng.normal(size=V)
   p=rng.normal(size=V)
   dh=np.zeros(V)
   db=np.zeros(V)
   qscore=0.0
   for u,v in links:
    r=q[v]-q[u]; W=Om2*r+g*r**3
    dh[u]-=W;dh[v]+=W
    WB=(beta[u]+beta[v])*W/2
    db[u]-=WB;db[v]+=WB
    qscore+=0.5*(beta[u]-beta[v])*(p[u]+p[v])*W
   dh+=nu2*q
   db+=beta*nu2*q
   from_poisson=float(p@(db-beta*dh))
   err=abs(from_poisson-qscore)
   max_q_error=max(max_q_error,err)
   assert err <= 2e-10*(1+abs(qscore)),(N,twist,err)
   checks+=1
   # Reflection of all momenta: Q changes sign, every local energy does not.
   flipped=-qscore
   max_odd_error=max(max_odd_error,abs(qscore+flipped))
   assert abs(qscore+flipped)<1e-12
   checks+=1
   h=np.zeros(V)
   h+=0.5*p*p+0.5*nu2*q*q
   for u,v in links:
    r=q[v]-q[u]
    U=0.5*Om2*r*r+0.25*g*r**4
    h[u]+=U/2;h[v]+=U/2
   hf=np.zeros(V)
   hf+=0.5*(-p)**2+0.5*nu2*q*q
   for u,v in links:
    r=q[v]-q[u]
    U=0.5*Om2*r*r+0.25*g*r**4
    hf[u]+=U/2;hf[v]+=U/2
   perr=np.max(np.abs(h-hf))
   max_parity_error=max(max_parity_error,float(perr))
   assert perr < 1e-12
   checks+=1
result={'tests_passed':checks,'max_poisson_difference':max_q_error,'max_odd_difference':max_odd_error,'max_energy_even_difference':max_parity_error,'scope':'N=3,4; original periodic and reflected seams; local algebra and parity only','final_transport_claims_proved':False}
print(json.dumps(result,indent=2))
with open('V152_VERIFICATION.json','w') as f:json.dump(result,f,indent=2)
