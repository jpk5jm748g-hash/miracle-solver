#!/usr/bin/env python3
"""Exact fixed-decoder arithmetic plus full-round noise and heat acceptance thresholds. No hardware measurement."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from fractions import Fraction as F
from math import isqrt,log,log1p,expm1,exp,pi
from pathlib import Path
import numpy as np,json,csv
P=Path(__file__).resolve().parent
Q=np.load(P/'r05_integer_codebook.npy');assert Q.dtype==np.int64 and Q.shape==(4096,12) and 48*int(abs(Q).max())**2<2**63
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
Tg=F('480e-9');Tr=F('579.155e-9');N=48;coh=144*F('0.000022');out=[]
for eta,w in zip(etas,worst):
 pg=4*F(w,den);rem=F('.01')-coh-pg;row=dict(eta=float(eta),assignment_upper_exact_fraction=str(pg),assignment_upper=float(pg),old_word_bound=float(pg+N*334*Tr),combined_gate_readout_budget_T1_10ms_Tphi_20ms=float(coh+pg+N*100*(Tg+Tr)+N*Tg/F('.040')),max_uniform_jump_hazard_with_Tphi_20ms=float((rem-N*Tg/F('.040'))/(N*(Tg+Tr))))
 out.append(row)
 print(row,flush=True)
# lower bound for all-excited state with ideal diagonal gates and independent zero-temperature damping
# exact expression, float evaluation only
T1=.003; tau=float(Tg);a=-expm1(-N*tau/T1);Tphi=.00015;q=-expm1(-tau/Tphi)/2;phase=-expm1(N*log1p(-q))
# Choi overlap for independent combined noise if channel factors after diagonal gates (not generally true for interleaved damping).
# More useful direct lower bounds are independent of interleaved diagonal gates for all-excited input and pure dephasing-only benchmark.
# universal fixed heat budget exact affine scenario; line/control split measured neither.
ledger=json.load(open(P/'r05_interfaces.json'));thermal=[]
for r in ledger['thermal']:
 thermal.append(dict(cryo=r['cryo'],controller_mW=r['controller_mW'],per_edge_cold_J_if_no_other_new_load=r['margin_full_round_W'][-1]*float(Tg+Tr)/144,margin_4K_W=r['margin_full_round_W'][1],allocated_wall_J_per_round=r['allocated_wall_with_probe_increment_W']*float(Tg+Tr),allocated_wall_J_per_attempted_CZ=r['allocated_wall_with_probe_increment_W']*float(Tg+Tr)/144))
res=dict(rows=out,scope='Exact rational arithmetic for fixed decoder; combined channel ceiling assumes diagonal readout POVM, hazard bound throughout all periods and per-edge ideal coherent bound; not certified bridge gate or physical receiver.',coherent_round_upper=float(coh),T1_3ms_ideal_round_damping_lower=a,independent_pure_dephasing_Tphi_150us=phase,T1_needed_for_one_percent_s=-N*tau/log1p(-.01),T1_needed_for_half_percent_s=-N*tau/log1p(-.005),thermal=thermal)
(P/'r06_budget.json').write_text(json.dumps(res,indent=2));print(json.dumps({k:v for k,v in res.items() if k!='rows'},indent=2))
