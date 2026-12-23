#!/usr/bin/env python3
"""V143 reproducibility: exact nine-edge local graph and finite harmonic-resolvent certificate.
Strictly static checks; not a long-time nonlinear transport simulation.
"""
import json, math
from pathlib import Path
import numpy as np
rng=np.random.default_rng(14320261025)
count=0
maxerr=0.
minimprove=1e9

def check(ok,detail):
 global count
 count+=1
 if not bool(ok):
  raise AssertionError(f"Check #{count}: {detail}")

def lattice(N,twisted):
 def at(i,j,k): return (i*N+j)*N+k
 def idx(x): return (x//(N*N),(x//N)%N,x%N)
 V=N**3; s=np.zeros(V,dtype=int);edges=[]
 for i in range(N):
  for j in range(N):
   for k in range(N):
    x=at(i,j,k)
    s[x]=at(i+1,j,k) if i+1<N else at(0,(-j)%N if twisted else j,k)
    edges.extend([(x,s[x],0),(x,at(i,(j+1)%N,k),1),(x,at(i,j,(k+1)%N),2)])
 sinv=np.argsort(s)
 def nb(x,axis):
  i,j,k=idx(x)
  if axis==0:return [int(s[x]),int(sinv[x])]
  if axis==1:return [at(i,(j+1)%N,k),at(i,(j-1)%N,k)]
  if axis==2:return [at(i,j,(k+1)%N),at(i,j,(k-1)%N)]
 return V,s,sinv,edges,nb

for N in range(3,13):
 for twisted in (False,True):
  V,s,sinv,edges,nb=lattice(N,twisted)
  edge_set={tuple(sorted((int(x),int(y)))) for x,y,axis in edges}
  check(len(edge_set)==3*V,'one bond per physical edge')
  for x,y,axis in edges:
   leaves_x=nb(x,(axis+1)%3)+nb(x,(axis+2)%3)
   leaves_y=nb(y,(axis+1)%3)+nb(y,(axis+2)%3)
   ten=[x,y]+leaves_x+leaves_y
   check(len(ten)==10 and len(set(ten))==10,f'10 distinct star vertices N={N} twisted={twisted}')
   check(all(tuple(sorted((x,z))) in edge_set for z in leaves_x),'left 4 arms are genuine bonds')
   check(all(tuple(sorted((y,z))) in edge_set for z in leaves_y),'right 4 arms are genuine bonds')
  for rep in range(12):
   aa=10**rng.uniform(-2,2);bb=10**rng.uniform(-2,2);T=10**rng.uniform(-2,2)
   gamma=aa+2*bb+4*aa*bb/(aa+bb)
   beta_old=2*T/(aa+2*bb);beta_star=2*T/gamma
   check(0<beta_star<beta_old,'uniform strict bond improvement')
   # exact inversion of the distinct 10-vertex local star (check independent of graph ordering)
   K=aa*np.eye(10)
   for i,j in [(0,1)]+[(0,l) for l in range(2,6)]+[(1,l) for l in range(6,10)]:
    d=np.zeros(10);d[i]=1;d[j]=-1
    K+=bb*np.outer(d,d)
   d=np.zeros(10);d[0]=1;d[1]=-1
   exact=T*(d@np.linalg.solve(K,d))
   maxerr=max(maxerr,abs(exact-beta_star))
   check(abs(exact-beta_star)<=5e-11*max(1.,beta_star),'9-edge Schur complement')
   g=10**rng.uniform(-2,2);dn=7 if N==3 else 6
   C142=aa+dn*(bb+6*g*T/(aa+2*bb))
   Cstar=aa+dn*(bb+6*g*T/gamma)
   m=lambda C:T*T/(2*C)*(bb+g*T/(2*C))**2
   check(0<Cstar<C142 and m(Cstar)>m(C142),'genuine improved current mass')
   minimprove=min(minimprove,m(Cstar)/m(C142))

# Exact harmonic K and graph-resolvent certificate checks on feasible V values.
resolv=[]
for N in (3,4,5):
 for twisted in (False,True):
  V,s,sinv,edges,nb=lattice(N,twisted)
  aa=1.1**2;bb=.75**2;T=1.4; dn=7 if N==3 else 6
  L=np.zeros((V,V))
  for x,y,_ in edges:
   L[x,x]+=1;L[y,y]+=1;L[x,y]-=1;L[y,x]-=1
  K=aa*np.eye(V)+bb*L
  Kin=np.linalg.inv(K)
  Betas=[]
  for x,y,_ in edges:
   b=T*(Kin[x,x]+Kin[y,y]-2*Kin[x,y])
   beta_star=2*T/(aa+2*bb+4*aa*bb/(aa+bb))
   check(b<=beta_star+1e-9,'full harmonic resolvent <= local 9-edge bound')
   Betas.append(b)
  beta=np.asarray(Betas)
  htrace=np.zeros(V)
  for x in range(V):
   h=np.zeros(V);h[s[x]]+=1;h[sinv[x]]-=1
   htrace[x]=h @ Kin @ h*T
  for g in (0.,.07,1.2):
   cx=np.zeros(V)
   for x in range(V):
    h=np.zeros(V);h[s[x]]+=1;h[sinv[x]]-=1
    # E(h^T HessU h) <= 2 c_x via exact harmonic BL for every bond
    z=np.asarray([(h[y]-h[x])**2 for x,y,_ in edges])
    cx[x]=aa+.5*np.dot(bb+3*g*beta,z)
   sigma=np.mean(1/cx)
   gamma=aa+2*bb+4*aa*bb/(aa+bb)
   Cstar=aa+dn*(bb+6*g*T/gamma)
   mres=T*T*sigma*.5*(bb+g*T*sigma*.5)**2
   mstar=T*T/(2*Cstar)*(bb+g*T/(2*Cstar))**2
   check(mres>=mstar-1e-10,'fully geometric resolvent mass >= 9-edge mass')
   if g==0:
    harmonic_current_mass=T*bb**2/(4*V)*htrace.sum()
    check(harmonic_current_mass>=mres-1e-9,'g=0 exact current mass >= certificate')
   resolv.append(dict(N=N,twisted=twisted,g=g,m_resolvent=mres,m_star=mstar,mean_inverse_c=sigma))

out={"version":"V143","checks_passed":count,"max_schur_numerical_error":maxerr,"min_gpositive_mstar_over_m142_on_random_tests":minimprove,"two_original_graphs":True,"N_checked_all_real_bonds":list(range(3,13)),"exact_harmonic_graphs":[3,4,5],"sample_resolvent":resolv,"claims":{"nine_edge_star":"analytically CLOSED","uniform_nonlinear_relative_current_mass":"analytically CLOSED","finite_graph_harmonic_resolvent_hierarchy":"analytically CLOSED","fixed_g_bulk_drude_zero":"OPEN","positive_finite_DC":"OPEN","nonlinear_Fourier":"OPEN"},"limitations":"No nonlinear time evolution, no mixing assumption, no DC numerical certification."}
Path(__file__).with_name('V143_VERIFICATION.json').write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n')
print('V143 checks passed:',count,'max inversion error:',maxerr,'min gain ratio:',minimprove)
for r in resolv:print('N',r['N'],'twisted',r['twisted'],'g',r['g'],'mass/res',round(r['m_resolvent'],8),'star',round(r['m_star'],8))
