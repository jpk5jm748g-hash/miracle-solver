#!/usr/bin/env python3
"""Recheck all frozen continuum dual inequalities without LP or floating solves."""
import json
from pathlib import Path
from fractions import Fraction as F
import spectral_r07 as s
from observables_r03 import log_interval, outward

def run():
 # Cross-check the new fixed-point interval logarithm against earlier rational series.
 for x in [F(1,10**9),F(1,3),F(1),F(7,5),F(2),F(25),F(2**30),F(123456789,987654321)]:
  a,b=s.log(x);c,d=log_interval(x);assert max(a,c)<=min(b,d)
 print('8 fixed-point logarithm cross-checks PASS',flush=True)
 d=s.load('spectral_r07_results.json');o,r,g,dl,du,lo,hi,features=s.prepare();assert [[t,str(k),str(a),str(b)] for t,k,a,b in features]==d['features'];ys=s.makegrid(g,d['proof_grid_subdivisions']);n=0
 for record in d['results']:
  K=F(record['K']);L,U=s.log(2*K)
  for cert in record['certificates']:
   sign=cert['sign'];coeff=list(map(F,cert['coefficients']));bound,shift,active=s.certify(K,ys,features,coeff,sign)
   assert shift==F(cert['intercept']) and active==cert['active'] and s.rational_floor(bound)==F(cert['objective_lower'])
   if sign==-1:
    matches=[f for f in features if f[0]=='r' and f[1]==K];u=min(f[3] for f in matches) if matches else F(1);cand=L+bound+(-s.log(u)[1] if u>0 else F(0));lo=max(lo,cand);assert s.rational_floor(cand)==F(cert['candidate'])
   else:
    T=s.tail_upper(K,o,du);cand=U-bound+T/dl if T is not None else hi;hi=min(hi,cand);assert s.rational_ceil(cand)==F(cert['candidate'])
   n+=1
 assert d['interval']==outward(lo,hi);print(n,'frozen continuum dual certificates PASS',d['interval'],flush=True)
if __name__=='__main__':run()
