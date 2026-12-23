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
def draw(n,s,g,rho,cdf,w0,mobile,seed):
 np.random.seed(seed);hits=0
 for rep in range(n):
  nl=np.random.poisson(g*s*rho)
  if nl==0: hits+=1;continue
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
  if mobile:
   order=np.argsort(ts);old=0.;v=np.zeros(3)
   for ix in order:
    t=ts[ix];dt=t-old;rem=1-old;left=1-t
    v=v*left/rem+np.sqrt(max(0.,dt*left/rem))*np.random.normal(0.,1.,3);X[ix]=v;old=t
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
  if survived:hits+=1
 return hits
# Rational enclosure for w0, sqrt(k), finite sum and tail. pi enclosed via Machin.
def atan(q,n=24):
 a=sum((F((-1)**i,(2*i+1)*q**(2*i+1)) for i in range(n)),F(0));b=a+F((-1)**n,(2*n+1)*q**(2*n+1));return min(a,b),max(a,b)
a,b=atan(5);c,d=atan(239);p0=F(3141592653589793,10**15);p1=p0+F(1,10**15);assert p0<=16*a-4*d<=16*b-4*c<=p1
Q=10**12
def sqrti(x):
 n=isqrt((x.numerator*Q*Q)//x.denominator);return F(n,Q),F(n+1,Q)
wlo=1/((2*p1)*sqrti(2*p1)[1]);whi=1/((2*p0)*sqrti(2*p0)[0]);zz=F(9,10);gg=F(50)
rlo=rhi=F(0);qintervals=[]
for k in range(1,K+1):
 sl,sh=sqrti(F(k));l=zz**k*wlo/(k*sh);h=zz**k*whi/(k*sl);qintervals.append((k,l,h));rlo+=l;rhi+=h
rtail=whi*zz**(K+1)/(1-zz);rhi+=rtail
records=[];n=100000;alpha=.01;ntests=8;eps=math.sqrt(math.log(2*ntests/alpha)/(2*n))
for j,s in enumerate((F(1,4),F(1,2),F(3,4),F(1))):
 # A lower bound on the conditional defect uses 1-exp(-x)>=x/(1+x).
 Bmin=sum((gg*s*l/(1+k*gg*s*whi) for k,l,h in qintervals),F(0)); Bmax=gg*s*rhi
 for mobile in (True,False):
  seed=20261204+2*j+int(mobile);h=int(draw(n,float(s),g,rho,cdf,w0,mobile,seed));p=h/n;tail=float(gg*s*rtail)
  lo=max(0,p-eps-tail);hi=min(1,p+eps+tail); anlo=math.exp(-float(Bmax));anhi=math.exp(-float(Bmin));assert lo<=anhi and hi>=anlo
  records.append(dict(s=float(s),mobile=mobile,n=n,seed=seed,hits=h,S=p,simultaneous_99_lower=lo,simultaneous_99_upper=hi,loop_tail=tail,analytic_exponent_lower=str(F((Bmin.numerator*Q)//Bmin.denominator,Q)),analytic_exponent_upper=str(F(-((-Bmax.numerator*Q)//Bmax.denominator),Q)),analytic_S_lower_display=anlo,analytic_S_upper_display=anhi))
  print('s',float(s),'mobile',mobile,'hits',h,'S',p,'99%',lo,hi,flush=True)
# Independent static estimator via averaging the per-anchored-loop survival
# for a single loop, rather than using a Poisson number of outer loops.
@njit
def single(n,s,g,cdf,w0,seed):
 np.random.seed(seed);hits=0
 for _ in range(n):
  k=np.searchsorted(cdf,np.random.random())+1;anchor=np.random.normal(0.,1.,3)
  a=np.random.random()*k*s;ac=int(a/s);ar=a-ac*s;anchor_time=ac+ar
  cnt=np.random.poisson(np.random.random()*g*w0*k*s);times=np.empty(cnt)
  for j in range(cnt):
   a=np.random.random()*k*s;cy=int(a/s);r=a-cy*s;times[j]=(cy+r-anchor_time)%k
  times.sort();v=np.zeros(3);old=0.;killed=False
  for t in times:
   dt=t-old;rem=k-old;left=k-t;v=v*left/rem+np.sqrt(max(0.,dt*left/rem))*np.random.normal(0.,1.,3);old=t
   delta=anchor+v
   if np.random.random()<np.exp(-.5*np.dot(delta,delta)):killed=True;break
  if not killed:hits+=1
 return hits
n2=200000;h2=int(single(n2,1.,g,cdf,w0,20261244));p2=h2/n2;eps2=math.sqrt(math.log(200)/(2*n2));lam=g*rho
cross=dict(n=n2,hits=h2,seed=20261244,S=math.exp(-lam*p2),lower=math.exp(-lam*min(1,p2+eps2)-float(gg*rtail)),upper=math.exp(-lam*max(0,p2-eps2)),coverage=.99)
print('static independent cross-check',cross,flush=True)
out=dict(model='ideal bath normal phase, g=50, z=0.9, m=M=sigma=beta=1',K=K,rho=float(rho),rho_rational_lower=str(rlo),rho_rational_upper=str(rhi),tail_bound=float(rtail),simultaneous_alpha=alpha,records=records,independent_static=cross,arithmetic='exact continuous path law, implemented floating RNG; Hoeffding independent ideal samples, no deterministic RNG guarantee',numpy=np.__version__)
(O/'THERMAL_NORMAL.json').write_text(json.dumps(out,indent=2)+'\n')
