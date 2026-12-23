#!/usr/bin/env python3
"""Exact finite grid: smaller independently scheduled blocks, delayed common seed.
Engineering CHSH lower bound is inherited from R06, not an experimental datum.
"""
from fractions import Fraction as F
from math import ceil,isqrt
import json
from pathlib import Path
from verify_r02 import witness,log2_bounds
from verify_r06 import physical
N=100_000_000; B=32; SMOOTH=PASS=42; PREC=192; LEAK=900
S_LO=F(280312934,100000000) # lower than exact R06 flag model
# Independently reconstruct exact R06 lower expression, no float comparison.
a=F(1414213562373095,10**15); upper=a+F(1,10**15)
x=F(2,5);z=F(3,50);h=F(99,100);q=(h*x)**2*(z-z**3/6)**4/2
d=F(1,10**9); eta=F(999,1000)**2;v=F(999,1000)*F(998,1000)
sh=(q*2*a*v*eta**2-(1-q)*d*2*upper)/(q+(1-q)*d)
assert sh>S_LO
W=(4+S_LO)/8

def threshold(g):
 p=g*W;lo=0;hi=int(N*p)+1
 def exp(j):return N*(p-F(j,N))**2/(2*p) if F(j,N)<=p else F(-1)
 while hi-lo>1:
  j=(hi+lo)//2
  if exp(j)>=56:lo=j
  else:hi=j
 assert exp(lo)>=56>exp(lo+1)
 return lo,exp(lo)

def budget(g):
 p=g+F(1,2000);tail=N*(p-g)**2/(2*p)
 assert tail>147 and p<F(1,2)
 C=(1-p)*log2_bounds(1/(1-g))[1]+p*log2_bounds(4/g)[1]
 L=PREC+ceil(N*C)+2
 assert F(10*N,2**PREC)<F(1,2**155)
 assert F(4,2**PREC)/(g/4)<F(1,2**180) and 3*N<2**180
 return L,tail

def optimize():
 slopes=[(F(j,100),*witness(F(j,100))) for j in range(240,283)]
 best=None; count=0
 for i in range(20,161):
  g=F(i,2000);j,e=threshold(g);L,t=budget(g);S=8*F(j,N)/g-4
  for s0,a,b in slopes:
   # sqrt(1+2*(42+42))=13; sqrt(10^8)=10000
   K=2*(4+ceil(4*a/g))*13*isqrt(N)
   k=(N*(b+a*(S-s0))-K).__floor__();m=k-1024
   obj=B*(m-L)-(2*N-1)
   cand=(obj,m,k,g,s0,j,L,K,S,e,t)
   if best is None or cand>best:best=cand
   count+=1
 net,m,k,g,s0,j,L,K,S,e,t=best
 assert net>0 and 0<m<2*N
 assert B*(2*F(1,2**SMOOTH)+F(1,2**(1+(k-m-LEAK)//2)))+2*B*F(1,2**149)<F(1,2**35)
 # honest independent gate: fixed 23-day attempt horizon sufficient for 3.2e9 admitted trials
 nu=F(5*10**9,3); H=23*86400; trials=B*N; eligible=int(nu*H)-1666*trials; mu=eligible*q
 assert mu>trials and (mu-trials)**2/(2*mu)>56
 return dict(candidates=count,rounds_per_block=N,blocks=B,raw_bits=2*N,output_bits=m,entropy_floor=k,penalty=K,gamma=str(g),s0=str(s0),wins=j,threshold_S=str(S),threshold_S_decimal=float(S),settings_seed_bits=L,common_seed_bits=2*N-1,gross=B*m,net=net,net_per_trial=net/(B*N),minimum_positive_blocks=(2*N-1)//(m-L)+1,score_chernoff=float(e),sampler_chernoff=float(t),security='abort-weighted <2^-35; <=900 bits extra leakage, independent seed after acquisition',horizon_days=23,timeout_exponent_lower=float((mu-trials)**2/(2*mu)),scope='inherited honest source target; exact finite grid, no actual Bell records')
if __name__=='__main__':
 v=optimize();print(json.dumps(v,indent=2));Path(__file__).with_name('design_r07.json').write_text(json.dumps(v,indent=2)+'\n')
