#!/usr/bin/env python3
"""Local finite-dimensional operator-norm diagnostic for R10 leakage theorem.
Does not assert actual correlated-bus jump operators or a verified truncated generator."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np,json,csv
from scipy.linalg import eigh_tridiagonal
from pathlib import Path
P=Path(__file__).resolve().parent
rows=list(csv.DictReader(open(P/'robust_filter.csv')));EC=.22311025;EJ=15.34756270;n=np.arange(-32,33);E,U=eigh_tridiagonal(4*EC*n*n,np.full(len(n)-1,-EJ/2));E-=E[0];M=np.abs(U.T@(n[:,None]*U));ratio=[M[j,j+1]/M[0,1] for j in range(7)]
kap=2*np.pi*.008;flux=json.load(open(P/'r08_common_600.json'))['incident_flux']*1e-9;eps=np.sqrt(kap*flux);tr=799.155
# Five-copy pulse area is 600 ns times original amplitude, as in R09.
L=26;J=5;out=[]
for row in rows:
 fr=float(row['fr_GHz']);g=float(row['g_MHz'])/1000;cp=float(row['Cport_fF'])*1e-15;blocks=[];base=[];i=0
 for N in range(L+1):
  j=np.arange(min(J,N+1));w,V=eigh_tridiagonal(E[j]-j*fr,g*np.array(ratio[:len(j)-1])*np.sqrt(N-j[:-1]));blocks.append((w[::-1]+N*fr,V[:,::-1],i));base.extend(range(len(j)));i+=len(j)
 d=len(base);a=np.zeros((d,d));jumps={};br=np.array(base)
 def resp(f):
  if f<=0:return 0.
  x=(f-fr*fr/f)/.08;gx=1.4*x;aa=1/(2*np.pi*f*1e9*cp*50);aa0=1/(2*np.pi*fr*1e9*cp*50)
  return (1+aa0*aa0)/((1+aa*gx)**2+(gx-aa*(1-gx*gx))**2)
 for N,(w,V,i) in enumerate(blocks):
  if N==0:continue
  e,W,k=blocks[N-1];j=np.arange(len(e));B=np.zeros((len(e),len(w)));B[j,j]=np.sqrt(N-j);A=W.T@B@V;a[k:k+len(e),i:i+len(w)]=A
  for s in range(len(w)):
   for t in range(len(e)):
    amp=np.sqrt(kap*resp(w[s]-e[t]))*A[t,s];jumps.setdefault((s,t),[]).append((k+t,i+s,amp))
 for b in [0,1]:
  p=np.flatnonzero(br==b);q=np.flatnonzero(br!=b);H=(a.T-a)[np.ix_(q,p)];hnorm=np.linalg.norm(H,2);bad=np.zeros(d)
  # Grouped jump has fixed source/destination branch, so offdiagonal dissipative cross term vanishes.
  for (s,t),val in jumps.items():
   if s==b and t!=b:
    for k,i,v in val:bad[i]+=v*v
  beta=max(bad);A=eps*600*hnorm;B=tr*beta
  out.append(dict(tone=int(row['tone']),branch=b,dimension=d,coherent_cross_norm_per_drive=float(hnorm),max_bad_rate_per_ns=float(beta),integrated_A=float(A),integrated_B=float(B),leakage_bound_uncapped=float((A+np.sqrt(B))**2),scope='Floating finite operator-norm diagnostic; no state-dependent bound.'))
with open(P/'r10_qnd_blocks.csv','w') as f:w=csv.DictWriter(f,fieldnames=out[0]);w.writeheader();w.writerows(out)
print('24 rows; A range',min(x['integrated_A'] for x in out),max(x['integrated_A'] for x in out),'B range',min(x['integrated_B'] for x in out),max(x['integrated_B'] for x in out));print('uncapped min/max',min(x['leakage_bound_uncapped'] for x in out),max(x['leakage_bound_uncapped'] for x in out))
