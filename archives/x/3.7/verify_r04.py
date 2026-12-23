#!/usr/bin/env python3
"""R04: exact rational finite-buffer, local dressing and scaling certificates."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
import contextlib, io, json, platform, sys
with contextlib.redirect_stdout(io.StringIO()):
    import verify_r03 as r3
ln,scale,add,sub,divpos,disp=r3.ln,r3.scale,r3.add,r3.sub,r3.divpos,r3.disp
r=F(9,11); K=scale(ln(1/r),F(1,2)); p=F(1,10)
N,M,A,B,E,sp,adj,wm,Z=r3.N,r3.M,r3.A,r3.B,r3.E,r3.sp,r3.adj,r3.wm,r3.Z
# On a fixed B configuration, conditional increments a have P(a)/P(-a)=r^{-a}.
mgf=0
for d in (1,3,6):
 for h in range(-d,d+1,2):
    plus=1/(1+r**h); minus=1-plus
    assert plus*r**h+minus*r**(-h)==1
    mgf+=1

def gate(z,m,i,cap):
 a=sp(z,i)*sum(sp(z,j) for j in adj[i]); new=m+a
 return (z^(1<<i),new) if 0<=new<=cap else (z,m)
small=[]; gate_checks=traj=0
for m0 in (0,1,2,3,4,6,12):
 cap=M+m0; failure=F(0); W=F(0); hist=defaultdict(F)
 for i in A:
  for z in range(2**N):
   for m in range(cap+1):
    zp,mp=gate(z,m,i,cap)
    assert E[zp]+2*mp==E[z]+2*m and gate(zp,mp,i,cap)==(z,m)
    gate_checks+=1
 for z0 in range(2**N):
  weight=wm[z0]/Z; z,m=z0,m0; pref=0; fail=False
  for i in A:
   pref+=sp(z0,i)*sum(sp(z0,j) for j in adj[i]); fail|=pref < -m0
   z,m=gate(z,m,i,cap)
  if fail: failure+=weight
  else: assert z==z0^r3.mask and m==m0+E[z0]
  assert 2*(m-m0)>=2*E[z0]
  W+=2*(m-m0)*weight; hist[m]+=weight
  for i in reversed(A): z,m=gate(z,m,i,cap)
  assert (z,m)==(z0,m0); traj+=1
 assert failure<=r**m0 and W>=2*r3.U
 sb=(F(0),F(0))
 for prob in hist.values(): sb=add(sb,scale(ln(prob),-prob))
 small.append({'initial_index':m0,'exact_failure':str(failure),'failure_decimal':float(failure),'bound':float(r**m0),'mean_energy_over_J':float(W),'entropy_nats':disp(sb)})
# Elementary rational 2x2 matrix arithmetic checks for a finite-depth noncommuting dressing.
def mul(a,b):return [[sum(a[i][k]*b[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
def trans(a):return [list(x) for x in zip(*a)]
def addm(a,b):return [[a[i][j]+b[i][j] for j in range(2)] for i in range(2)]
def sm(a,c):return [[v*c for v in row] for row in a]
I=[[1,0],[0,1]]; X=[[0,1],[1,0]]; Zm=[[1,0],[0,-1]]
Up=[[F(4,5),-F(3,5)],[F(3,5),F(4,5)]]; Um=mul(X,Up)
for spin,u in ((1,Up),(-1,Um)):
 assert mul(u,trans(u))==I
 assert mul(mul(u,Zm),trans(u))==addm(sm(X,F(24,25)),sm(Zm,F(7*spin,25)))
assert mul(X,Zm)!=mul(Zm,X)
# Ground-start collective positive-only work store. The proof in text also handles irrational spectra.
# For the exact enumerator use energies +/-1; rational weights proportional to 1,r.
collective=[]
for n in (4,16,64):
 from math import comb
 dist=defaultdict(F); avg=F(0); old=F(0); fail=F(0)
 for k in range(n+1):
  pr=F(comb(n,k))*r**(n-k)/(1+r)**n; e=2*k-n
  dist[max(0,2*e)]+=pr; avg+=max(0,2*e)*pr; old+=2*e*pr
  if e<=0: fail+=pr
 assert sum(dist.values())==1 and avg>=old and old==2*n*p
 # Squared Chernoff coefficient: (2sqrt(r)/(1+r))^(2n).
 assert fail*fail <= (4*r/(1+r)**2)**n
 collective.append({'copies':n,'work_mean_over_J':float(avg),'nonpositive_prob':float(fail),'battery_support':len(dist)})
# Uniform array design, P equal ports, n_A per port. Exact rational log enclosures.
Nb=64**3; Mb=3*Nb; A_min=2*Mb*p # energy/J
rows=[]
for P in (1,4,16,64,256,1024):
 n=Nb//(2*P); assert 2*P*n==Nb
 m0=0
 while r**m0>F(1,n*n):m0+=1
 delta=r**m0; D=m0+6*n+1
 entropy=scale(ln(D),P); C=add(scale(K,2*P*m0),scale(ln(1/(1-r)),P)) # beta C_init upper
 betaA=scale(K,A_min)
 err=scale(K,4*Mb*delta)
 # Lower bound on Delta F_B/(A + C_init), conservative source lower bound.
 loss=add(err,entropy); denom=add(betaA,C)
 eta=divpos(sub(betaA,loss),denom)
 assert eta[0]>0 and eta[1]<=1
 rows.append({'ports':P,'sites_per_port':n,'buffer_index_per_port':m0,'dimension_per_port':D,'underflow_bound_per_port':float(delta),'union_bound':float(min(1,P*delta)),'beta_prep_cost_upper':disp(C),'source_plus_buffer_efficiency_lower_enclosure':disp(eta),'pulse_layers':n,'ideal_gate_time_g_times_t':n*3.141592653589793/2})
assert F(rows[0]['source_plus_buffer_efficiency_lower_enclosure'][0])>F(997,1000)
# Ground-start truncated reflection: for L>=4, d=6, energy increments in 4J.
# Preparation resource bound with q=r^2 and D=3n+1. No underflow probability needed for exergy.
q=r*r; ground=[]; betaA=scale(K,A_min)
for P in (1,4,16,64,256,1024):
 n=Nb//(2*P); D=3*n+1
 entropy=scale(ln(D),P); C=scale(ln(1/(1-q)),P)
 eta=divpos(sub(betaA,entropy),add(betaA,C))
 assert eta[0]>0 and eta[1]<=1
 ground.append({'ports':P,'dimension_per_port':D,'pulse_layers':n,'beta_prep_cost_upper':disp(C),'efficiency_lower_enclosure':disp(eta)})
# Finite-time full-rank battery preparation: exact quench-reset-quench model.
eps=F(1,Nb**2); epsprime=eps/2; D=Mb//2+1
# e^{-Gamma_B t}=eps/(2-eps), so final mixture is exact.
x=eps/(2-eps); assert x+(1-x)*epsprime==eps
Cfinite=scale(ln(1/(epsprime*(1-q))),q)
# delta trace distance <= eps, energy width=2JM, Audenaert entropy bound.
h=add(scale(ln(eps),-eps),scale(ln(1-eps),-(1-eps)))
err=add(scale(K,2*Mb*eps),add(h,scale(ln(D-1),eps)))
eta_finite=divpos(sub(sub(betaA,ln(D)),err),add(betaA,Cfinite))
assert eta_finite[0]>F(997,1000) and eta_finite[1]<=1
finiteprep={'epsilon':str(eps),'beta_work_prep_upper':disp(Cfinite),'GammaB_t_prep':disp(ln(1/x)),'beta_output_exergy_error_upper':disp(err),'efficiency_lower_enclosure':disp(eta_finite)}
result={'python' :sys.version,'platform':platform.platform(),'mgf_exact_checks':mgf,'finite_gate_checks':gate_checks,'forward_inverse_checks':traj,'small_torus':small,'dressing_exact_rational_checks':'PASS','collective_ground_buffer':collective,'large_torus':{'N':Nb,'M':Mb,'tanh_K':'1/10','betaJ':disp(K),'source_exergy_lower_over_J':str(A_min),'designs':rows,'ground_start_designs':ground,'finite_rank_preparation':finiteprep},'notes':'Exact Fraction assertions and outward logarithm intervals; floating displays only. Large-system rows evaluate proved bounds, not a simulation. No external specialist solver.'}
print(json.dumps(result,indent=2))
