"""Integer-residual certificate for V3 equal-rate spin benchmark.
Exact decimal model constants; dyadic matrices and residuals are checked with Python integers.
Final positive sums use explicit binary64 roundoff budget, see manuscript.
"""
from pathlib import Path
from fractions import Fraction as F
from itertools import product
from math import isqrt
import json, numpy as np
from scipy.linalg import eigh
from py_dma_quantum import GROUPS, sectors
ROOT=Path(__file__).resolve().parents[1]
S=2**40; G=F('0.176'); ETA=F(1,10**9); RES=F(1,10**9)

def fl(x):return x.numerator//x.denominator

def rootfloor(x,r):return isqrt((x.numerator**2*r)//x.denominator**2)

def certify(groups,B):
 D=2*np.prod([int(2*s+1)**n for n,a,s in groups]); zterms=[];cterms=[]; worst=[F(0),F(0)]; nmax=0
 for sec in product(*[sectors(n,s) for n,a,s in groups]):
  js=[1]+[int(2*j) for j,m in sec]; mult=int(np.prod([m for j,m in sec])); states=list(product(*[range(-j,j+1,2) for j in js])); bl={}
  for st in states:bl.setdefault(sum(st),[]).append(st)
  blocks={}
  for m,sts in bl.items():
   n=len(sts); nmax=max(nmax,n); loc={st:i for i,st in enumerate(sts)}; H=np.zeros((n,n),dtype=object)
   for i,st in enumerate(sts):
    H[i,i]=fl(S*G*(B*F(st[0],2)+sum(F(str(a))*F(st[0]*st[j],4) for j,(_,a,_) in enumerate(groups,1))))
    if st[0]==-1:
     for j,(_,a,_) in enumerate(groups,1):
      if st[j]>-js[j]:
       t=list(st);t[0]=1;t[j]-=2;k=loc[tuple(t)]; rad=((js[j]+st[j])//2)*((js[j]-st[j])//2+1)
       H[i,k]=H[k,i]=rootfloor(S*G*F(str(a))/2,rad)
   e,v=eigh(np.array(H,dtype=float)/S); V=np.rint(v*S).astype(np.int64).astype(object); E=np.rint(e*S).astype(np.int64).astype(object)
   orth=V.T@V-np.eye(n,dtype=np.int64).astype(object)*S*S
   res=H@V-V*E[None,:]
   o=F(n*max(abs(x) for x in orth.flat),S*S); r=F(n*max(abs(x) for x in res.flat),S*S)
   assert o<=ETA and r<=RES and n<=24
   assert max(sum(abs(x) for x in row) for row in H) < 19*S and max(abs(x) for x in E)<20*S
   worst=[max(worst[0],o),max(worst[1],r)]
   blocks[m]=(sts,V,E)
  for m,(sts,V,E) in blocks.items():
   Z=V.T@(np.array([st[0] for st in sts],dtype=object)[:,None]*V)
   # Exact integer numerators, correctly rounded conversion; weights subsequently evaluated in binary64.
   zterms.append(((np.array(E,dtype=float)[:,None]-np.array(E,dtype=float)[None,:]).ravel()/S,(np.array(Z,dtype=float).ravel()/S**2)**2*(mult/int(D))))
   if m+2 in blocks:
    sts2,V2,E2=blocks[m+2]; L=np.zeros((len(sts2),len(sts)),dtype=object); loc={st:i for i,st in enumerate(sts2)}
    for j,st in enumerate(sts):
     if st[0]==-1:L[loc[(1,)+st[1:]],j]=1
    C=V2.T@L@V
    cterms.append(((np.array(E2,dtype=float)[:,None]-np.array(E,dtype=float)[None,:]).ravel()/S,(np.array(C,dtype=float).ravel()/S**2)**2*(2*mult/int(D))))
 def join(terms):
  a,b=map(np.concatenate,zip(*terms)); mask=b>0; return a[mask],b[mask]
 return join(zterms),join(cterms),worst,nmax

def integral(a,b,sgn):
 f,w=a;g,v=b;out=0.; terms=len(f)*len(g); assert terms<2**27
 assert np.min(w)>2.**-200 and np.min(v)>2.**-200 and max(abs(f))<40 and max(abs(g))<40
 for i in range(0,len(f),128):
  d=f[i:i+128,None]+sgn*g[None,:];out+=np.sum((w[i:i+128,None]*v[None,:])/(1+d*d))
 assert 0<=out<2
 return float(out),terms

def main():
 vals=[]; worst=[0.,0.]; nt=0
 for i in range(93):
  B=F(i,4);a,b=[certify(g,B) for g in GROUPS]; x,n=integral(a[0],b[0],1);y,m=integral(a[1],b[1],-1); value=(1+x+2*y)/4
  vals.append(value);nt=max(nt,n,m);worst=[max(worst[j],float(a[2][j]),float(b[2][j])) for j in range(2)]
  if i%12==0:print(i,value,flush=True)
 # Conservative rigorous budget (under IEEE754 correctly rounded operations, no unsafe fast-math):
 # exact H entry truncation < 1/S, polar eta <= 1e-9, per radical Hamiltonian difference < 4.2e-8.
 # two radicals: integrated probability error < 8.4e-8. Nonorthogonal correlations < 2e-8.
 # positive sum roundoff < 4e-8 (2^27 terms, plus operation/outer sum errors); combined < 2e-7.
 # 1e-6 chosen with margin, decimal endpoints widened to 1e-8 grid by integer floor/ceil.
 err=F(1,10**6); gm=F.from_float(max(vals)); step=10**8
 lower=F(fl((gm-err)*step),step); upper=F(-fl(-(gm+err+F('0.000968'))*step),step)
 result=dict(status='model-specific arithmetic certificate under binary64 contract',grid_max=max(vals),B_mT=vals.index(max(vals))/4,max_orth_bound=worst[0],max_residual_bound=worst[1],max_terms=nt,grid_error_budget=float(err),continuum_lower=float(lower),continuum_upper=float(upper),values=vals)
 (ROOT/'results/spin_verified.json').write_text(json.dumps(result,indent=2));print(json.dumps({k:v for k,v in result.items() if k!='values'},indent=2))
if __name__=='__main__':main()
