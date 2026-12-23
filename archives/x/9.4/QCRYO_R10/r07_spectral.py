#!/usr/bin/env python3
"""Frequency-resolved local RWA photon-loss channels; independent secular transitions only."""
import json,numpy as np,csv
from pathlib import Path
from scipy.linalg import eigh_tridiagonal
P=Path(__file__).resolve().parent;rows=list(csv.DictReader(open(P/'robust_filter.csv')));EC=.22311025;EJ=15.34756270
n=np.arange(-32,33);E,U=eigh_tridiagonal(4*EC*n*n,np.full(len(n)-1,-EJ/2));E-=E[0];M=np.abs(U.T@(n[:,None]*U));ratios=np.array([M[j,j+1]/M[0,1] for j in range(7)])
L=18;J=6;kap=2*np.pi*8e6;out=[];details=[]
for i,row in enumerate(rows,1):
 fr=float(row['fr_GHz']);g=float(row['g_MHz'])/1000;blocks=[]
 for N in range(L+1):
  j=np.arange(min(J,N+1));d=E[j]-j*fr;off=g*ratios[j[:-1]]*np.sqrt(N-j[:-1]);w,V=eigh_tridiagonal(d,off);blocks.append((w[::-1]+N*fr,V[:,::-1]))
 mx=0.; minsep=1e10; mw=None;band=0;mxin=0.
 for N in range(1,L+1):
  w,V=blocks[N];v,W=blocks[N-1];B=np.zeros((len(v),len(w)));j=np.arange(len(v));B[j,j]=np.sqrt(N-j);A=W.T@B@V
  for a in range(min(2,len(w))):
   q=0.;qi=0.
   for b in range(len(v)):
    if b==a:continue
    f=w[a]-v[b];p=A[b,a]**2
    if f<=0:continue
    q+=p
    if p>1e-10:minsep=min(minsep,abs(f-fr));details.append(dict(tone=i,N=N,source=a,destination=b,f_GHz=float(f),weight=float(p)))
    if abs(f-fr)<=.050:qi+=p;band+=1
   if q>mx:mx=float(q);mw=[N,a]
   mxin=max(mxin,qi)
 out.append(dict(tone=i,worst_cross_weight=mx,worst_source=mw,unfiltered_rate_s_inv=kap*mx,uniform_power_suppression_sufficient_dB=10*np.log10(kap*mx/10),min_significant_offset_from_fr_GHz=minsep,within_50MHz_count=band,within_50MHz_max_weight=mxin))
with open(P/'r07_spectral.csv','w') as f:w=csv.DictWriter(f,fieldnames=details[0]);w.writeheader();w.writerows(details)
(P/'r07_spectral.json').write_text(json.dumps(dict(rows=out,scope='Finite local RWA static dressed eigenstates; cross-branch rates in fully secular independent-frequency Markov model with bare linewidth. 10/s is a design allocation, not inferred from measurements. Bound on uniform suppression is sufficient within that model, not a necessary pointwise filter shape.'),indent=2));print([(x['tone'],round(x['unfiltered_rate_s_inv']),round(x['uniform_power_suppression_sufficient_dB'],2),round(x['min_significant_offset_from_fr_GHz'],3),x['within_50MHz_count']) for x in out])
