"""All-density mobile ideal bath: finite loop soup plus infinite-line capacity.
No space/time discretization. Statistical claims assume independent ideal samples.
Floating RNG and arithmetic are not interval-certified.
"""
import math,json
from pathlib import Path
import numpy as np
from numba import njit
from scipy.special import zeta
R=Path(__file__).resolve().parents[1]; O=R/'verification/v15'
w0=(2*math.pi)**-1.5; K=512; H=512; rho=.25
ks=np.arange(1,K+1); q=w0/ks**1.5; rt=q.sum(); rc=w0*zeta(1.5,1.); condensate=rho-rc
cdf=np.cumsum(q)/rt;cdf[-1]=1.
@njit
def draw(n,s,g,rt,cond,cdf,w0,H,mobile,seed):
 np.random.seed(seed); survived_n=0
 for rep in range(n):
  nl=np.random.poisson(g*s*rt); nc=np.random.poisson(g*s*cond); totaln=nl+nc
  if totaln==0: survived_n+=1;continue
  lens=np.empty(totaln,np.int64);offs=np.empty(totaln+1,np.int64);offs[0]=0
  for j in range(totaln):
   if j<nl:
    k=np.searchsorted(cdf,np.random.random())+1;lens[j]=k
    count=np.random.poisson(np.random.random()*g*w0*k*s)
   else:
    lens[j]=0;count=np.random.poisson(g*w0*H*s)
   offs[j+1]=offs[j]+count+1
  ts=np.empty(offs[-1]);lags=np.empty(offs[-1]);
  for j in range(totaln):
   start=offs[j];end=offs[j+1];k=lens[j]
   if k>0:
    a=np.random.random()*k*s;cy=int(a/s);r=a-cy*s;anchor=cy+r;ts[start]=r;lags[start]=0.
    for p in range(start+1,end):
     a=np.random.random()*k*s;cy=int(a/s);r=a-cy*s;ts[p]=r;lags[p]=(cy+r-anchor)%k
   else:
    r=np.random.random()*s;ts[start]=r;lags[start]=0.
    for p in range(start+1,end):
     a=np.random.random()*s;ts[p]=a;lags[p]=(r-a)%1.+np.random.randint(H)
  X=np.zeros((offs[-1],3))
  if mobile:
   order=np.argsort(ts);old=0.;v=np.zeros(3)
   for ix in order:
    t=ts[ix];dt=t-old;rem=1-old;left=1-t
    v=v*left/rem+np.sqrt(max(0.,dt*left/rem))*np.random.normal(0.,1.,3);X[ix]=v;old=t
  survived=True
  for j in range(totaln):
   start=offs[j];end=offs[j+1];k=lens[j]
   anchor=X[start]+np.random.normal(0.,1.,3);v=np.zeros(3);old=0.;killed=False
   order=np.argsort(lags[start+1:end])+start+1
   for ix in order:
    t=lags[ix];dt=t-old
    if k>0:
     rem=k-old;left=k-t;v=v*left/rem+np.sqrt(max(0.,dt*left/rem))*np.random.normal(0.,1.,3)
    else: v=v+np.sqrt(max(0.,dt))*np.random.normal(0.,1.,3)
    old=t;delta=anchor+v-X[ix]
    if np.random.random()<np.exp(-.5*np.dot(delta,delta)):killed=True;break
   if not killed:survived=False;break
  if survived:survived_n+=1
 return survived_n
if __name__=='__main__':
 records=[];n=50000;eps=math.sqrt(math.log(2*8/.01)/(2*n))
 for g in (4.,12.):
  for s in (.5,1.):
   for mobile in (True,False):
    seed=20261207+len(records);h=int(draw(n,s,g,rt,condensate,cdf,w0,H,mobile,seed));p=h/n
    loop_tail=g*s*2*w0/math.sqrt(K)
    past_tail=condensate*g*s*min(1.,2*g*w0/math.sqrt(2+H))
    loop_tail=math.ceil(loop_tail*1e8)/1e8;past_tail=math.ceil(past_tail*1e8)/1e8
    lo=max(0.,p-eps-loop_tail);hi=min(1.,p+eps+past_tail)
    r=dict(g=g,s=s,mobile=mobile,n=n,seed=seed,hits=h,estimate_truncated=p,lower=lo,upper=hi,loop_tail=loop_tail,past_tail=past_tail)
    print(r,flush=True);records.append(r)
 out=dict(model='ideal condensed bath, rho=1/4, beta=m=M=sigma=1',critical_density=rc,condensate_density=condensate,loop_cutoff=K,past_period_cutoff=H,simultaneous_confidence=.99,hoeffding_radius=eps,records=records,scope='Ideal independent random draws; floating RNG not interval-certified; analytic truncation bounds evaluated in floating point, displayed rounded upward.')
 (O/'CONDENSED_MOBILE_MC.json').write_text(json.dumps(out,indent=2)+'\n')
