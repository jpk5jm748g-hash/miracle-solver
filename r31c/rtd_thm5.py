#!/usr/bin/env python3
"""Re-verification of the archived Theorem-5 multipliers (a, lambda) of Table 14.2.4 rows
[0.10,0.40], [0.15,0.29] (R1 supply/shunts) and the R2 row [0.13,0.32] on BOTH the raw piecewise
R1 spline and the stitched (continuous) R1 spline used by the orbit validator.  Exact Fractions,
Bernstein subdivision (as RTD_R12/code/r2_bound.py test())."""
import json, os, sys
from fractions import Fraction as Q
from math import comb
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rtd_model import raw_pieces, stitched, DD
def add(a,b):
    c=[Q(0)]*max(len(a),len(b))
    for i,x in enumerate(a):c[i]+=x
    for i,x in enumerate(b):c[i]+=x
    return c
def mul(a,b):
    c=[Q(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):c[i+j]+=x*y
    return c
def scale(a,s): return [s*x for x in a]
def shift(a,x,h): return [sum(a[k]*comb(k,j)*x**(k-j)*h**j for k in range(j,len(a))) for j in range(len(a))]
def bern(a):
    n=len(a)-1; return [sum(a[j]*Q(comb(k,j),comb(n,j)) for j in range(k+1)) for k in range(n+1)]
def test(kn,ps,Vs,R,a,lam,lo,hi):
    leaves=[]
    def check(p,x,h,depth):
        b=bern(shift(p,x,h)); lb=min(b)
        if lb>=0: leaves.append(lb); return True
        if depth>=20: return False
        return check(p,x,h/2,depth+1) and check(p,x+h/2,h/2,depth+1)
    for j in range(len(kn)-1):
        l=max(lo,kn[j]); h=min(hi,kn[j+1])
        if h<=l: continue
        f=ps[j]; q=add([kn[j],Q(1)],scale(f,R)); p=add(mul(add(q,[-a*Vs]),f),scale(add(q,[-Vs]),-lam))
        if not check(p,l-kn[j],h-l,0): return None
    return len(leaves),min(leaves)
osc=json.load(open(os.path.join(DD,'oscillator.json'))); r2=json.load(open(os.path.join(DD,'r2_refine.json')))['best']['efficiency']
rows=[(json.load(open(os.path.join(DD,'r2_bound.json'))),osc,'R1'),(json.load(open(os.path.join(DD,'r2_optimized_bound.json'))),r2,'R2')]
models={'raw':raw_pieces(),'stitched':stitched()[:2]}
for certs,par,tag in rows:
    Vs=Q(par['bias_supply_V']); R=Q(par['Rs_ohm']); ratio=Q(par['Gr_mS'])/(Q(par['Gr_mS'])+Q(par['Gl_mS']))
    for c in certs:
        lo,hi=map(Q,map(str,c['interval']))
        if (tag,c['interval']) not in [('R1',[0.1,0.4]),('R1',[0.15,0.29]),('R2',[0.13,0.32])]: continue
        a=Q(c['a']); lam=Q(c['lambda_A'])
        for mname,(kn,ps) in models.items():
            res=test(kn,ps,Vs,R,a,lam,lo,hi)
            if res: print(f"CERTIFIED: RTD 14.2 Thm 5 row {tag} D=[{float(lo)},{float(hi)}] V on {mname} R1 spline: (q0-aVs)F-lambda(q0-Vs)>=0 on D, {res[0]} Bernstein leaves, min coeff {float(res[1]):.4e} W; eta_port<=gamma(1-a)={float(ratio*(1-a))*100:.5f}% for every periodic orbit with internal voltage in D",flush=True)
            else: print(f"FAILED: Thm 5 row {tag} D=[{float(lo)},{float(hi)}] on {mname} spline",flush=True)
