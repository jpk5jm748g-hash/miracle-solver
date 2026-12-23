"""Normal-phase ideal Bose gas: exact-in-path-law Poisson sampler.
Finite length K tail bounded explicitly. No space/time grid; floating RNG is not
certified. Independent static trace sampling is a cross-check, not proof.
"""
from pathlib import Path
import math,json,sys
import numpy as np
from numba import njit
from fractions import Fraction as F
from math import isqrt
from scipy.special import zeta
R=Path(__file__).resolve().parents[1]; O=R/'verification/v14'
# Units hbar=m=M=sigma=beta=1, z=0.9, g=50.
K=256;z=.9;g=50.;beta=1.;w0=(2*np.pi)**(-1.5)
ks=np.arange(1,K+1);q=w0/ks**1.5;rho_k=z**ks*q;rho=rho_k.sum();cdf=np.cumsum(rho_k)/rho;cdf[-1]=1.
@njit
def draw_momentum(n,s,g,rho,cdf,w0,P,seed):
 np.random.seed(seed);hits=0.
 for rep in range(n):
  Xs=np.sqrt(s*(1-s))*np.random.normal(0.,1.,3);phase=np.cos(P*Xs[0]);nl=np.random.poisson(g*s*rho)
  if nl==0: hits+=phase;continue
  leng=np.empty(nl,np.int64);counts=np.empty(nl,np.int64);offs=np.empty(nl+1,np.int64);offs[0]=0
  for j in range(nl):
   k=np.searchsorted(cdf,np.random.random())+1;leng[j]=k
   counts[j]=np.random.poisson(np.random.random()*g*w0*k*s);offs[j+1]=offs[j]+counts[j]+1
  total=offs[-1];ts=np.empty(total);bt=np.empty(total)
  for j in range(nl):
   k=leng[j];start=offs[j];a=np.random.random()*k*s;ac=int(a/s);ar=a-ac*s;anchor=ac+ar
   ts[start]=ar;bt[start]=0.
   for p in range(start+1,offs[j+1]):
    a=np.random.random()*k*s;cy=int(a/s);r=a-cy*s;ts[p]=r;bt[p]=(cy+r-anchor)%k
  X=np.zeros((total,3))
  if True:
   order=np.argsort(ts);old=0.;v=np.zeros(3)
   for ix in order:
    t=ts[ix];dt=t-old;rem=s-old;left=s-t
    v=v*left/rem+Xs*dt/rem+np.sqrt(max(0.,dt*left/rem))*np.random.normal(0.,1.,3);X[ix]=v;old=t
  survived=True
  for j in range(nl):
   start=offs[j];end=offs[j+1];k=leng[j];anchor=X[start]+np.random.normal(0.,1.,3);v=np.zeros(3);old=0.;killed=False
   order=np.argsort(bt[start+1:end])+start+1
   for ix in order:
    t=bt[ix];dt=t-old;rem=k-old;left=k-t
    v=v*left/rem+np.sqrt(max(0.,dt*left/rem))*np.random.normal(0.,1.,3);old=t
    delta=anchor+v-X[ix]
    if np.random.random()<np.exp(-.5*np.dot(delta,delta)):
     killed=True;break
   if not killed:survived=False;break # this candidate becomes an accepted killing loop
  if survived:hits+=phase
 return hits
records=[];n=100000;eps=2*math.sqrt(math.log(2*6/.01)/(2*n));tail=g*w0*z**(K+1)/(1-z)
for j,s in enumerate((.25,.5,.75)):
 for P in (1.,2.):
  seed=20261260+2*j+int(P);v=draw_momentum(n,s,g,rho,cdf,w0,P,seed)/n
  records.append(dict(s=s,P=P,n=n,seed=seed,S=v,lower=v-eps-tail,upper=v+eps+tail))
  print(records[-1],flush=True)
free=draw_momentum(n,.5,0.,rho,cdf,w0,2.,20261290)/n;exact=math.exp(-.5*4*.5*.5);assert abs(free-exact)<.02
(O/'THERMAL_MOMENTUM.json').write_text(json.dumps(dict(records=records,free_crosscheck=dict(estimate=free,exact=exact),tail=tail),indent=2)+'\n')
