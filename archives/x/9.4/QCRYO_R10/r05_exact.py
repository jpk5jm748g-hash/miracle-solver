#!/usr/bin/env python3
"""Exact graph verification and integer-arithmetic Mills bounds for an archived fixed codebook."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np, json, math, csv, sys
from pathlib import Path
from fractions import Fraction as F
P=Path(__file__).resolve().parent
# Triangular prism: use color i for edge (i,i+1) on both triangles. At vertex i missing color i+1 modulo 3.
V=list(np.ndindex(4,4,3));slots=[[] for i in range(6)]
for x in range(0,4,2):
 for y in range(4):
  for z in range(3):
   for xx in [x,x+1]: slots[z].append(((xx,y,z),(xx,y,(z+1)%3)))
   slots[(z+1)%3].append(((x,y,z),(x+1,y,z)))
for x,y,z in V:
 if x%2:slots[3].append(((x,y,z),((x+1)%4,y,z)))
 slots[4+y%2].append(((x,y,z),(x,(y+1)%4,z)))
E={tuple(sorted((v,tuple((v[k]+(k==j))%[4,4,3][k] for k in range(3))))) for v in V for j in range(3)}
assert len(E)==144 and all(len(sl)==24 and len({v for e in sl for v in e})==48 for sl in slots)
assert {tuple(sorted(e)) for sl in slots for e in sl}==E
# Fixed decoder: archive integer centers explicitly. Recompute centers using R04 recipe, then quantize.
d=np.load(P/'r04_codebook.npz');k=list(d['times_ns']).index(420.);z=d['words'];fo=d['tones_Hz'];w=2*np.pi*fo*1e-9;t=420.;s=1j*(w[None,:]-w[:,None]);G=np.where(abs(s)<1e-14,1,np.expm1(s*t)/np.where(abs(s)<1e-14,1,s*t));ev,U=np.linalg.eigh(G);W=U@np.diag(1/np.sqrt(ev))@U.conj().T
M=d['means'][k]@W.T*np.sqrt(float(d['photonflux'])*1e-9*6.5e9/fo.max());ph=[]
for j in range(12):
 ii=np.flatnonzero(z[:,j]==-1);ph.append(np.angle(np.mean(M[ii+(1<<j),j]-M[ii,j])))
H=(M*np.exp(-1j*np.array(ph))).real
scale=10**6;candidate=np.rint(H*scale).astype(np.int64);qp=P/'r05_integer_codebook.npy'
if not qp.exists() or '--regenerate-codebook' in sys.argv: np.save(qp,candidate)
Q=np.load(qp);assert Q.shape==(4096,12) and Q.dtype==np.int64
norm=(Q*Q).sum(axis=1);assert 4*12*int(abs(Q).max())**2<2**63
# Actual mean error <= 0.01 relative to exact stored integer centers / scale (not a claim about hardware).
# For x>=0 with x<= (d-0.02)/sqrt(2), use d >= x sqrt(2)+0.02;
# ceil squared thresholds with an exact upper rational for sqrt(2).
sq2=F('1.414213562374');assert sq2**2>2;pi_lower=F('3.14159');assert F('2.5066')**2<2*pi_lower
step=100;nb=1200;den=10**15
threshold=[];prob=[]
for i in range(nb+1):
 x=F(i,step);v=((sq2*x+F('0.02'))*scale)**2;threshold.append(-(-v.numerator//v.denominator))
 if i==0: p=F(1,2)
 else:
  a=x*x/2;term=F(1);S=term
  for j in range(1,80):term*=a/j;S+=term
  p=min(F(1,2),1/(F('2.5066')*x*S))
 v=p*den;prob.append(-(-v.numerator//v.denominator))
threshold=np.array(threshold,dtype=np.int64);prob=np.array(prob,dtype=np.int64);worst=0;minD=2**63-1
for st in range(0,4096,128):
 D=norm[st:st+128,None]+norm[None,:]-2*(Q[st:st+128]@Q.T);assert D.min()>=0
 D[np.arange(128),np.arange(st,st+128)]=2**63-1
 minD=min(minD,int(D.min()));idx=np.maximum(0,np.searchsorted(threshold,D,side='right')-1);p=prob[idx];p[np.arange(128),np.arange(st,st+128)]=0
 worst=max(worst,int(p.sum(axis=1).max()))
# Tail length 159.154943 ns, round upward to 159.155 ns; aggregate hazard bound 334/s.
err=4*F(worst,den)+48*334*F('579.155e-9');assert err<F('.01')
old=json.load(open(P/'system_ledger.json'));wall=[]
for r in old['rows']:
 # Remove one control line, keep baseline allocation rates; line thermal vector from R03.
 heat=[x-y for x,y in zip(r['heat_W'],[.068,.0012,7e-6,.6e-6,.019e-6])];m=[x-y for x,y in zip(old['robust_capacity_W'],heat)]
 # Upper bound on joint-stage additional static load, not actual demand.
 wall.append(dict(cryo=r['cryo'],controller_mW=r['controller_mW'],ports=r['ports']-1,baseline_wall_W=r['wall_W']-5,heat_W=heat,margin_W=m,edge_4K_mW=m[1]*1000/144,edge_20mK_nW=m[-1]*1e9/144,exergy_floor_W=sum(q*(300/T-1) for q,T in zip(heat,[45,4.2,.9,.1,.02]))))
# A full round includes 144 gates, hence a telescoping channel bound, not a measured logical error.
per=F('0.000681');round_error=144*per;period=F('1059.155e-9');perreq=(F('.01')-err)/144
# quantum optical coherent-state Poisson tail at mean 8 (not valid for arbitrary driven dressed states).
# floating diagnostic via exact finite sum and exponential.
from scipy.stats import poisson
p8=float(poisson.sf(8,8));p33=float(poisson.sf(33,8))
res=dict(schedule=dict(slots=slots,counts=[len(s) for s in slots],round_ns=1059.154943,degree_lower=6,edges=144),decoder=dict(scale=scale,centers=4096,ordered_pairs=4096*4095,min_squared_distance_integer=minD,group_error_upper_fraction=str(F(worst,den)),group_error_upper=float(F(worst,den)),word_error_upper_fraction=str(err),word_error_upper=float(err),eta=.5,mean_error_norm=.01),thermal=wall,round_gate_bound=float(round_error),round_with_readout_union_bound=float(round_error+err),required_per_gate_for_combined_one_percent=float(perreq),poisson_at_mean8=dict(prob_gt8=p8,prob_gt33=p33))
(P/'r05_exact.json').write_text(json.dumps(res,indent=2));print(json.dumps({k:v for k,v in res.items() if k!='schedule'},indent=2))
