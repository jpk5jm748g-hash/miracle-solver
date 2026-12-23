#!/usr/bin/env python3
"""Spectral-measure LP proposals with continuum rational dual certificates.
No spectral discretization is assumed in accepted bounds.
"""
import json, math, sys
from pathlib import Path
from fractions import Fraction as F
import numpy as np
from scipy.optimize import linprog
from functools import lru_cache
from observables_r03 import log_interval, outward,rl,ru
from gaussian_helium import PI
QLOG=10**32
@lru_cache(None)
def series_scaled(t):
    # Exact outward fixed-point powers on 0 <= t <= 1/3.
    assert 0<=t<=F(1,3)
    a=(t*QLOG).numerator//(t*QLOG).denominator; b=-((-t*QLOG).numerator//(-t*QLOG).denominator)
    # lower/upper enclosures of t^2 at scale QLOG.
    aa=a*a//QLOG; bb=(b*b+QLOG-1)//QLOG; lo=hi=0
    for j in range(30):
        d=2*j+1;lo+=2*a//d;hi+=(2*b+d-1)//d
        a=a*aa//QLOG;b=(b*bb+QLOG-1)//QLOG
    # 2*t^61/(61*(1-t^2)) <= 9/(4*61*3^61).
    rem=F(9,4*61*3**61)*QLOG;hi+=-((-rem).numerator//(-rem).denominator)
    return F(lo,QLOG),F(hi,QLOG)
@lru_cache(None)
def log(q):
    assert q>0
    n=0
    while q>2:q/=2;n+=1
    while q<1:q*=2;n-=1
    a,b=series_scaled((q-1)/(q+1));c,d=series_scaled(F(1,3))
    return (a+n*c,b+n*d) if n>=0 else (a+n*d,b+n*c)
def load(n):return json.loads(Path(n).read_text())
def rational_floor(x,d=10**12):return F((x*d).numerator//(x*d).denominator,d)
def rational_ceil(x,d=10**12):return -rational_floor(-x,d)
# y=1/lambda; normalized energy-weighted measure. Features k*y/(1+k*y), y*g, (y*g)^2.
def feat(y,k):return k*y/(1+k*y)

def prepare():
 o=load('observables_r06_results.json');r=load('response_r06_refined_results.json');g=rational_floor(F(o['dipole_gap_lower']));dl,du=map(F,o['D_exact']);ml,mu=map(F,o['current_norm_squared']);mi=F(o['TRK_inverse_moment']);lo,hi=map(F,r['bethe_interval'])
 # All 138 response constraints, normalized with outer division; include first and inverse moments.
 features=[('m',g,ml*g/du,mu*g/dl),('q',g,mi*g*g/du,mi*g*g/dl)]
 for p in r['points']:
  k=F(p['k']);a,b=map(F,p['G']);features.append(('r',k,k*a/du,min(F(1),k*b/dl)))
 # Pointwise upper bounds for J(k)=D-kG(k), from existing trace-subtracted force estimate.
 tail=load('vector_tail_r05_results.json');CN=F(o['contact_nuclear_exact'][1]);UN=F(o['nuclear_trace_upper']);BN=F(tail['laplacian_true_norm_upper']);U=F(o['energy_interval'][1]);
 for j in range(6,27):
  for fac in [F(1),F(3,2)]:
   k=2**j*fac; bounds=[]
   for a in [F(1,4),F(3,8),F(7,16),F(15,32),F(31,64)]:
    b=1-(F(5,2)/(1-2*a)+U)/k
    if b<=0:continue
    c=16*PI[1]**3*UN**2/rl(a*b);af=2*ru(8*PI[1]*CN/rl(a*b));bf=16*BN/rl(b)
    bounds.extend([c/rl(k),(af/rl(rl(k))+bf/rl(k))**2])
   if bounds:features.append(('r',k,max(F(0),1-min(bounds)/dl),F(1)))
 return o,r,g,dl,du,lo,hi,[(t,k,rational_floor(a),rational_ceil(b)) for t,k,a,b in features]

def fv(y,f):
 typ,k,_,_=f
 return feat(y,k) if typ=='r' else k*y if typ=='m' else (k*y)**2

def fv2(a,b,f):
 typ,k,_,_=f
 # second derivative magnitude upper
 return 2*k*k/(1+k*a)**3 if typ=='r' else F(0) if typ=='m' else 2*k*k

def makegrid(g,sub=8):
 # rational geometric grid with 8 cells per octave, including endpoint y=0
 ym=1/g; ys=[F(0)]
 for j in range(-40,8):
  for i in range(sub):
   x=F(2)**j*(1+F(i,sub))
   if x>=ym:return ys+[ym]
   ys.append(x)
 raise AssertionError("grid too short")

def proposal(K,ys,features,sgn):
 y=np.array(list(map(float,ys)));ff=[];bounds=[]
 for typ,k,a,b in features:
  u=float(k)*y
  ff.append(u/(1+u) if typ=='r' else u if typ=='m' else u*u);bounds.append((float(a),float(b)))
 A=np.array(ff);ab=np.array(bounds);c=sgn*np.log1p(float(K)*y)
 # minimize sgn*f over probabilities, dual lower bound to that objective.
 ans=linprog(c,A_ub=np.vstack([A,-A]),b_ub=np.r_[ab[:,1],-ab[:,0]],A_eq=np.ones((1,len(y))),b_eq=[1.],bounds=(0,None),method='highs')
 if not ans.success:raise RuntimeError(ans.message)
 n=len(features);v=ans.ineqlin.marginals;coeff=[F(round(float(x)*10**10),10**10) for x in v[:n]-v[n:]]
 return coeff,ans.fun

def certify(K,ys,features,coeff,sgn):
 active=[(f,c) for f,c in zip(features,coeff) if c]
 # For h(y)=sgn log(1+Ky)-sum c_i f_i(y), lower bound from endpoint enclosures minus
 # (b-a)^2/8 sup |h''|, derived from linear interpolation remainder.
 vals=[]
 for y in ys:
  L,U=log(1+K*y);v=L if sgn==1 else -U
  vals.append(v-sum(c*fv(y,f) for f,c in active))
 a0=None
 for j,(a,b) in enumerate(zip(ys,ys[1:])):
  # Only positive curvature can dip below the secant; bound h'' above.
  # log'' negative, so sgn=+1 need not include it. -c*feature'' positive only c>0 for r; q when c<0.
  H=K*K/(1+K*a)**2 if sgn==-1 else F(0)
  for f,c in active:
   typ=f[0]
   if (typ=='r' and c>0) or (typ=='q' and c<0):H+=abs(c)*fv2(a,b,f)
  q=min(vals[j],vals[j+1])-(b-a)**2*H/8
  a0=q if a0 is None else min(q,a0)
 shift=rational_floor(a0);bound=shift+sum(c*(f[2] if c>=0 else f[3]) for f,c in active)
 return bound,shift,len(active)

def tail_upper(K,o,du):
 # Existing trace-subtracted theorem: integral_K^infty J(t)/t dt upper.
 tail=load('vector_tail_r05_results.json');CN=F(o['contact_nuclear_exact'][1]);UN=F(o['nuclear_trace_upper']);BN=F(tail['laplacian_true_norm_upper']);U=F(o['energy_interval'][1]);T=[]
 for a in [F(1,4),F(3,8),F(7,16),F(15,32),F(31,64)]:
  b=1-(F(5,2)/(1-2*a)+U)/K
  if b<=0:continue
  c=16*PI[1]**3*UN**2/rl(a*b);af=2*ru(8*PI[1]*CN/rl(a*b));bf=16*BN/rl(b)
  T.extend([2*c/rl(K),2*af*af/rl(K)+F(8,3)*af*bf/(rl(K)*rl(rl(K)))+bf*bf/K])
 return min(T) if T else None

def run():
 o,r,g,dl,du,lo,hi,features=prepare();ys=makegrid(g,8);ys2=makegrid(g,32);out=[];prev=(lo,hi)
 print('features',len(features),'proposal grid',len(ys),'proof grid',len(ys2),flush=True)
 for K in map(F,[8,16,24,32,64,256,1024,4096,16384,65536,262144,1048576,4194304,16777216]):
  rec={'K':str(K),'certificates':[]};L,U=log(2*K)
  for sign in [-1,1]:
   coeff,p=proposal(K,ys,features,sign);bound,shift,n=certify(K,ys2,features,coeff,sign)
   # Jensen tail lower: E[-log(1-w)] >= -log(E[1-w]), where 1-w=K G(K)/D.
   # G points at K, else direct spectral inequality kG<=1. Exact upper on E[1-w].
   if sign==-1:
    match=[f for f in features if f[0]=='r' and f[1]==K];u=min(f[3] for f in match) if match else F(1)
    j=-log(u)[1] if u>0 else F(0);cand=L+bound+j;lo=max(lo,cand)
   else:
    T=tail_upper(K,o,du);cand=U-bound+T/dl if T is not None else hi;hi=min(hi,cand)
   rec['certificates'].append({'sign':sign,'coefficients':[str(c) for c in coeff],'intercept':str(shift),'objective_lower':str(rational_floor(bound)),'candidate':str(rational_floor(cand) if sign==-1 else rational_ceil(cand)),'active':n,'proposal':p});print('K',K,'sign',sign,'active',n,'proposal',p,'bound',float(bound),'candidate',float(cand),'interval',float(lo),float(hi),flush=True)
  out.append(rec)
  Path('spectral_r07_results.json').write_text(json.dumps({'prior':outward(*prev),'interval':outward(lo,hi),'features':[[t,str(k),str(a),str(b)] for t,k,a,b in features],'proof_grid_subdivisions':32,'results':out},indent=2)+'\n')
 assert lo<=hi
if __name__=='__main__':run()
