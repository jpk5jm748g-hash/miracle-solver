#!/usr/bin/env python3
"""Integer orbit commutators; rational certificates, floating trial search only."""
from verify_r2 import act,check_positive,quadratic
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
from pathlib import Path
import csv,json,platform,sys
import numpy as np
import scipy
from scipy.sparse import coo_matrix,eye,vstack
from scipy.sparse.linalg import lsmr
ROOT=Path(__file__).resolve().parent; J={(2,3):1,(3,2):-1}; S=10**10

def basis(R,p):
 for n in range(2,R+1):
  for a,z,b in product((1,2,3),product(range(4),repeat=n-2),(1,2,3)):
   s=(a,)+z+(b,); t=s[::-1]
   if s<t and s.count(2)%2==p:yield {s:1,t:-1}
def matrices(B):
 D=[act(p) for p in B]; keys=sorted(set(J)|{s for p in D for s in p}); ix={s:i for i,s in enumerate(keys)}
 triples=[(ix[s],j,v) for j,p in enumerate(D) for s,v in p.items()];r,c,v=zip(*triples)
 A=coo_matrix((v,(r,c)),shape=(len(keys),len(B)),dtype=float).tocsr()
 return A,np.array([J.get(s,0) for s in keys],float)
def trial(B,y):
 c=[int(round(float(v)*S)) for v in y];X=defaultdict(int)
 for p,k in zip(B,c):
  if k:
   for s,v in p.items():X[s]+=k*v
 X={s:v for s,v in X.items() if v};return X,act(X),{''.join(map(str,min(p))):k for p,k in zip(B,c) if k}
def norm(X):return F(sum(v*v for v in X.values()),S*S)
def evaltrial(X,AX,eta,kind):
 if kind=='lower':return eta*(2*F(sum(v*X.get(s,0) for s,v in J.items()),S)-eta**2*norm(X)-norm(AX))
 r={s:-v for s,v in AX.items()}
 for s,v in J.items():r[s]=r.get(s,0)+v*S
 ans=norm(r)+eta**2*norm(X);return ans/eta if eta else ans

def main():
 rows=[];trials=[];ms=[];P=J.copy();mrows=[]
 for r in range(19):
  ms.append(sum(c*c for c in P.values()));mrows.append({'r':r,'moment':ms[-1],'orbits':len(P),'max_support':max(map(len,P))})
  if r<18:P=act(P)
 assert ms[:11]==json.loads((ROOT/'verification_r2.json').read_text())['moments'];print('moments',mrows[-1],flush=True)
 drows=[];ab=[]
 for n in range(1,10):
  G=[[ms[i+j] for j in range(1,n+1)] for i in range(1,n+1)];check_positive(G);d=ms[0]-quadratic(G,ms[1:n+1]);assert d>=0 and (not drows or d<=F(drows[-1]['upper_exact']));drows.append({'degree':n,'upper_exact':str(d),'upper':float(d)})
  for eta in map(F,['1/10','1/4','1/2','1','2','4','8']):
   q=[]
   for s in (0,1):
    M=[[eta**2*ms[i+j+s]+ms[i+j+s+1] for j in range(n)] for i in range(n)];check_positive(M);q.append(quadratic(M,ms[s:s+n]))
   lo=eta*q[0];hi=(ms[0]-q[1])/eta;assert lo<=hi
   ab.append({'eta':str(eta),'degree':n,'lower_exact':str(lo),'upper_exact':str(hi),'lower':float(lo),'upper':float(hi)})
 for R in range(2,8):
  for p in (0,1):
   B=list(basis(R,p));A,b=matrices(B);j=np.array([sum(v*J.get(s,0) for s,v in w.items()) for w in B]);
   for eta in map(F,(['0'] if p==0 else [])+['1/4','1/2','1','2','4']):
    kind='lower' if p else ('upper' if eta else 'drude')
    if eta:
     a=float(eta)*np.sqrt(2);AA=vstack([A,a*eye(len(B))],format='csr');bb=np.r_[np.zeros(A.shape[0]),j/a] if p else np.r_[b,np.zeros(len(B))]
    else:AA=A;bb=b
    y=lsmr(AA,bb,atol=1e-11,btol=1e-11,maxiter=4000)[0];X,AX,c=trial(B,y);v=evaltrial(X,AX,eta,kind)
    rows.append({'support':R,'eta':str(eta),'kind':kind,'basis':len(B),'exact':str(v),'value':float(v)});trials.append({'support':R,'eta':str(eta),'kind':kind,'coefficients':c,'scale':S,'exact':str(v)})
  print('R',R,[(r['kind'],r['eta'],r['value']) for r in rows if r['support']==R and r['eta'] in ('0','1')],flush=True)
 # Exact check of residual moment data and positive Stieltjes extensions.
 n=9;witnesses={}
 for mode in ('gap','atom','flat'):
  c=F(1,100) if mode!='gap' else F(0)
  while True:
   t=[F(s)-(c if i==0 else 0) if mode=='atom' else F(s)-c/F(2*i+1) if mode=='flat' else F(s) for i,s in enumerate(ms)]
   G=[[t[i+j] for j in range(n+1)] for i in range(n+1)];H=[[t[i+j+1] for j in range(n)] for i in range(n)]
   try:check_positive(G);check_positive(H);break
   except AssertionError:c/=2;assert c>0
  ext=quadratic(H,t[n+1:2*n+1])+1;check_positive([[(t+[ext])[i+j+1] for j in range(n+1)] for i in range(n+1)])
  witnesses[mode]={'mass':str(c),'extension_s19':str(ext),'dc':'0' if mode=='gap' else 'infinite' if mode=='atom' else f'{c} * pi/2'}
 best=[]
 for eta in ['1/4','1/2','1','2','4']:
  v=[r for r in rows if r['eta']==eta];l=max((r for r in v if r['kind']=='lower'),key=lambda r:F(r['exact']));u=min((r for r in v if r['kind']=='upper'),key=lambda r:F(r['exact']));assert F(l['exact'])<=F(u['exact']);best.append({'eta':eta,'lower':l,'upper':u})
 for fn,data in [('moments_r3.csv',mrows),('abel_r3.csv',ab),('drude_r3.csv',drows),('local_r3.csv',rows)]:
  with (ROOT/fn).open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
 (ROOT/'trials_r3.json').write_text(json.dumps(trials,separators=(',',':'))+'\n')
 summary={'status':'PASS exact rational certificate checks; numerical proposals only','python':sys.version,'platform':platform.platform(),'scipy':scipy.__version__,'numpy':np.__version__,'moments':ms,'last_drude_moment':drows[-1],'last_moment_abel':[r for r in ab if r['degree']==9],'best_local_drude':min((r for r in rows if r['kind']=='drude'),key=lambda r:F(r['exact'])),'best_local_abel':best,'moment_witnesses':witnesses}
 (ROOT/'verification_r3.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
if __name__=='__main__':main()
