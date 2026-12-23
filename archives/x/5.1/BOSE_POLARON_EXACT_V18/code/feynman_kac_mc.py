#!/usr/bin/env python3
"""Finite-sector sign-free continuous-time Feynman-Kac walk Monte Carlo.
Unbiased partition trace estimator and finite-sample Hoeffding confidence
for 729-dimensional P=0 fiber. Deterministic exact diagonalization cross-check.
This does not replace large-N continuum QMC.
"""
import os, json, math, numpy as np
from scipy.sparse import coo_matrix
from scipy.linalg import eigvalsh
ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT=os.path.join(ROOT,'verification')
q=3
pts=[(a,b,c) for a in range(3) for b in range(3) for c in range(3)]
pos={p:i for i,p in enumerate(pts)}
def shift(p,ax,s):
 z=list(p);z[ax]=(z[ax]+s)%3;return tuple(z)
def w(p):return 64//(4**sum(x!=0 for x in p))
neighbor=[];pot0=[];potg=[]
for r1 in pts:
 for r2 in pts:
  jumps=[]
  for ax in range(3):
   for s in [-1,1]:
    jumps += [27*pos[shift(r1,ax,s)]+pos[r2],27*pos[r1]+pos[shift(r2,ax,s)],27*pos[shift(r1,ax,-s)]+pos[shift(r2,ax,-s)]]
  neighbor.append(jumps)
  p0=3*(r1==r2)
  pot0.append(p0); potg.append(p0+(w(r1)+w(r2))/6)
neighbor=np.array(neighbor,dtype=np.int16)
pot0=np.array(pot0,dtype=float);potg=np.array(potg,dtype=float)
D=729;BETA=.10;N=1000000;ALPHA=.01;SEED=20261124
rng=np.random.default_rng(SEED)
starts=rng.integers(0,D,size=N,dtype=np.int16)
counts=rng.poisson(18*BETA,size=N)
w0=np.zeros(N);wg=np.zeros(N)
for k in range(int(counts.max())+1):
 ids=np.where(counts==k)[0]
 if len(ids)==0:continue
 cur=starts[ids].copy(); start=cur.copy()
 times=np.sort(rng.uniform(0,BETA,size=(len(ids),k)),axis=1) if k else np.empty((len(ids),0))
 evs=rng.integers(0,18,size=(len(ids),k)) if k else np.empty((len(ids),0),dtype=int)
 inte0=np.zeros(len(ids));integ=np.zeros(len(ids));prev=np.zeros(len(ids))
 for s in range(k):
  dt=times[:,s]-prev
  inte0+=dt*pot0[cur]; integ+=dt*potg[cur]
  cur=neighbor[cur,evs[:,s]]
  prev=times[:,s]
 dt=BETA-prev
 inte0+=dt*pot0[cur]; integ+=dt*potg[cur]
 mask=cur==start
 w0[ids]=mask*np.exp(-inte0)
 wg[ids]=mask*np.exp(-integ)
 print('k=',k,'paths=',len(ids)) if k<=2 else None

# 99% simultaneous confidence using union bound + Hoeffding for two means
m0=float(w0.mean());mg=float(wg.mean())
eps=math.sqrt(math.log(4/ALPHA)/(2*N))
z0lo=D*max(0,m0-eps);z0hi=D*min(1,m0+eps)
zglo=D*max(0,mg-eps);zghi=D*min(1,mg+eps)
assert zglo>0 and z0lo>0
DeltaF_low= -math.log(zghi/z0lo)/BETA
DeltaF_high= -math.log(zglo/z0hi)/BETA
print('MC sample means and Hoeffding error',m0,mg,eps)
print('99% simultaneous trace bounds Z0',z0lo,z0hi,'Zg',zglo,zghi)
print('99% DeltaF',DeltaF_low,DeltaF_high)
# deterministic full numerical eigenspectra of P=0 fiber (not formal cert)
rr=np.repeat(np.arange(D),18);cc=neighbor.ravel(); vals=-np.ones(D*18)
A=coo_matrix((vals,(rr,cc)),shape=(D,D)).toarray()
A[np.arange(D),np.arange(D)] +=18
E0=eigvalsh(A+np.diag(pot0),check_finite=False)
Eg=eigvalsh(A+np.diag(potg),check_finite=False)
Z0=float(np.exp(-BETA*E0).sum());Zg=float(np.exp(-BETA*Eg).sum())
DeltaF_det= -math.log(Zg/Z0)/BETA
print('deterministic diagonalization Z0,Zg,DeltaF',Z0,Zg,DeltaF_det)
assert z0lo <= Z0 <= z0hi and zglo <= Zg <= zghi and DeltaF_low<=DeltaF_det<=DeltaF_high
result={ 'model':'3D Z3^3 N=2 interacting Bose polaron, P=0 fiber','beta':BETA,'n_paths':N,'seed':SEED,
 'confidence_familywise':1-ALPHA,'confidence_method':'independent paths + exact Hoeffding with union bound for 2 traces',
 'mc_trace0':D*m0,'mc_traceg':D*mg,
 'Z0_99CI':[z0lo,z0hi],'Zg_99CI':[zglo,zghi],
 'DeltaF_99CI':[DeltaF_low,DeltaF_high],
 'deterministic_numeric_trace0':Z0,'deterministic_numeric_traceg':Zg,'deterministic_numeric_DeltaF':DeltaF_det,
 'scope':'Finite lattice P=0 fiber only. 99% over random draws, not a proof-assistant deterministic interval.',
 'hopping_rate':18,'path_weight':'return_indicator*exp(-integral_0^beta V(X_s)ds)'}
with open(os.path.join(OUT,'FEYNMAN_KAC_MC.json'),'w') as f:json.dump(result,f,indent=2)
