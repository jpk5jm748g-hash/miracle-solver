"""Exact rate/energy optimum in the R06 discrete serial-gate model."""
from fractions import Fraction as F
from math import ceil,isqrt
from pathlib import Path
import json
G=F(1,10**6); fcap=F(5*10**9,3); x=F(2,5);z=F(3,50);h=F(99,100)
q=(h*x)**2*(z-z**3/6)**4/2 # conservative honest true-herald probability, not measured

def rate(f):return f*q/(1+(ceil(G*f)-1)*q)
def cost(f,P0,e0,e1=F(0)):return e1+(P0+e0*f)/rate(f)
def endpoints():
 k=int(G*fcap);return [F(i)/G for i in range(1,k+1)]+([fcap] if G*fcap!=k else [])
def exact_opt(P0,e0,e1=F(0)):
 E=endpoints();rf=max(E,key=rate);ef=min(E,key=lambda f:cost(f,P0,e0,e1));k=int(G*fcap)
 # For fixed G f integer, cost = e1 + e0(1-q)/q + P0 G + A/k + e0*k.
 A=P0*G*(1-q)/q
 r=isqrt((A/e0).__floor__()) if e0 else k
 C=[F(max(1,min(k,i)))/G for i in [r,r+1,1,k]]+[fcap] if k else [fcap]
 assert rate(rf)==max(rate(f) for f in [F(k)/G,fcap] if f>0)
 assert cost(ef,P0,e0,e1)==min(cost(f,P0,e0,e1) for f in C)
 return dict(endpoint_count=len(E),rate_opt_Hz=float(rf),rate_at_model_opt=float(rate(rf)),energy_opt_Hz=float(ef),energy_J_per_admission=float(cost(ef,P0,e0,e1)),rate_at_energy_opt=float(rate(ef)),baseline_W=float(P0),energy_attempt_J=float(e0),energy_admitted_J=float(e1))
if __name__=='__main__':
 # Illustrative chosen costs only; not component specifications.
 v=exact_opt(F(1,100),F(1,10**8));print(json.dumps(v,indent=2));Path(__file__).with_name('gate_r07.json').write_text(json.dumps(v,indent=2)+'\n')
