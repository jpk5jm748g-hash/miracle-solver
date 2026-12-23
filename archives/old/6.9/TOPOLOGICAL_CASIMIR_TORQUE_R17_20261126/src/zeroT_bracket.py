#!/usr/bin/env python3
"""Mathematical monotonicity brackets for zero-T dispersive Casimir-Polder integral.
Numerical endpoint eval uses 60-digit mpmath, not a formally directed MPFR backend.
"""
import json,sys,time
from pathlib import Path
from mpmath import mp
mp.dps=65
root=Path(__file__).resolve().parent.parent
result=[]
X=mp.mpf(25)
N=40000
Oa=mp.mpf('1.5e15');ga=mp.mpf('.12e15');Ob=mp.mpf('1.8e15');gb=mp.mpf('.14e15')
clight=mp.mpf('299792458')
def Q(x):return x**4/2+2*x**3+mp.mpf('4.5')*x*x+mp.mpf('5.5')*x+mp.mpf('3.25')
def tail(x):return mp.exp(-2*x)*Q(x)
for d_um in (2,4,6):
 d=mp.mpf(d_um)*mp.mpf('1e-6')
 def f(x):
  xi=clight*x/d
  return Oa**2/(Oa**2+ga*xi+xi**2) * Ob**2/(Ob**2+gb*xi+xi**2)
 h=X/N
 low=mp.mpf(0);up=mp.mpf(0)
 f_left=f(mp.mpf(0));w_left=tail(mp.mpf(0))
 t=time.perf_counter()
 for j in range(N):
  x=(j+1)*h
  f_right=f(x);w_right=tail(x)
  mass=w_left-w_right
  low+=mass*f_right
  up+=mass*f_left
  f_left=f_right;w_left=w_right
 up+=tail(X)
 row={'d_um':d_um,'segments':N,'X':float(X),'lower':float(low),'upper':float(up),
      'width':float(up-low),'lower_str':mp.nstr(low,35),'upper_str':mp.nstr(up,35),
      'endpoint_precision_decimals':65,'seconds':round(time.perf_counter()-t,2)}
 print(row,flush=True);result.append(row)
out=root/'results/zeroT_brackets.json';out.write_text(json.dumps(result,indent=2)+'\n')
