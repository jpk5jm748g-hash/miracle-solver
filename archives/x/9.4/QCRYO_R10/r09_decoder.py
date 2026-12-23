#!/usr/bin/env python3
"""Exact fixed-decoder arithmetic plus full-round noise and heat acceptance thresholds. No hardware measurement."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from fractions import Fraction as F
from math import isqrt,log,log1p,expm1,exp,pi
from pathlib import Path
import numpy as np,json,csv
P=Path(__file__).resolve().parent
Q=np.load(P/'r09_integer_codebook.npy');assert Q.dtype==np.int64 and Q.shape==(4096,12) and 48*int(abs(Q).max())**2<2**63
norm=(Q*Q).sum(axis=1);scale=10**6;den=10**15;step=100;nb=1200
# upward rational Mills bounds for a grid of normalized distances. pi >3.14159.
assert F('2.5066')**2<2*F('3.14159')
prob=[]
for i in range(nb+1):
 x=F(i,step)
 if i==0:p=F(1,2)
 else:
  a=x*x/2;term=F(1);s=term
  for j in range(1,80):term*=a/j;s+=term
  p=min(F(1,2),1/(F('2.5066')*x*s))
 v=p*den;prob.append(-(-v.numerator//v.denominator))
prob=np.array(prob,dtype=np.int64);etas=list(map(F,['.5','.6','.7','.8','.9','1']));tables=[]
for eta in etas:
 # ceil sqrt(1/eta)*10^12 from exact rational comparisons
 X=F(10**24)/eta;r=isqrt(X.numerator//X.denominator)+1;root=F(r,10**12);assert root*root>1/eta
 thresholds=[]
 for i in range(nb+1):
  v=((root*F(i,step)+F('.02'))*scale)**2;thresholds.append(-(-v.numerator//v.denominator))
 tables.append(np.array(thresholds,dtype=np.int64))
worst=[0]*len(etas)
for st in range(0,4096,128):
 D=norm[st:st+128,None]+norm[None,:]-2*(Q[st:st+128]@Q.T);assert D.min()>=0;D[np.arange(128),np.arange(st,st+128)]=2**63-1
 for i,t in enumerate(tables):
  idx=np.maximum(0,np.searchsorted(t,D,side='right')-1);p=prob[idx];p[np.arange(128),np.arange(st,st+128)]=0;worst[i]=max(worst[i],int(p.sum(axis=1).max()))
Tg=F('480e-9');Tr=F('799.155e-9');N=48;coh=144*F('0.0000003946');out=[]
for eta,w in zip(etas,worst):
 pg=4*F(w,den);rem=F('.01')-coh-pg;row=dict(eta=float(eta),assignment_upper_exact_fraction=str(pg),assignment_upper=float(pg),old_word_bound=float(pg+N*334*Tr),combined_gate_readout_budget_T1_10ms_Tphi_20ms=float(coh+pg+N*100*(Tg+Tr)+N*Tg/F('.040')),max_uniform_jump_hazard_with_Tphi_20ms=float((rem-N*Tg/F('.040'))/(N*(Tg+Tr))))
 out.append(row)
 print(row,flush=True)

(P/"r09_decoder.json").write_text(json.dumps(dict(rows=out,scope="Exact fixed integer decoder with stipulated mean error <=.01 and Gaussian model; protocol budget uses isolated 3.946e-7 edge allowance (zero spectator error in scenario), r=100/s, Tphi=20ms, no physical membership."),indent=2))
