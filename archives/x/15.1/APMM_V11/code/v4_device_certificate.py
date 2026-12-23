#!/usr/bin/env python3
"""Interval Floquet stability and exact rational adaptive instrument error budgets."""
from mpmath import iv
from fractions import Fraction as F
from pathlib import Path
import json
iv.dps=35; I=iv.mpf;D=Path(__file__).resolve().parents[1]/'data'
def mult(A,B):return [[sum(A[i][k]*B[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
def floquet(q):
 a=-2*I('.07')/(I('1836.15267343')*I('.04')**2);N=2048;h=iv.pi/N;P=[[I(1),I(0)],[I(0),I(1)]]
 assert abs(a).b+2*abs(q).b < I(1)
 # A=[[0,1],[u,0]], A^2=u I. Fourth Taylor exp polynomial.
 for k in range(N):
  u=-a+2*q*iv.cos(2*(I(k)+I('.5'))*h);w=h*h*u;v=1+w/2+w*w/24;z=h*(1+w/6);P=mult([[v,z],[u*z,v]],P)
 # true-frozen error <= exp(pi)*L*pi*h/4; poly error product <= N e^pi h^5/120 (each truncated norm <= e^h)
 delta=iv.exp(iv.pi)*(4*abs(q)*iv.pi*h/4+N*h**5/120);tr=P[0][0]+P[1][1];err=2*delta;encl=tr+I([-err.b,err.b]);assert encl.a>I(-2) and encl.b<I(2)
 return dict(a=str(a),q=str(q),N=N,polynomial_trace=str(tr),trace_error_bound=str(err),trace_enclosure=str(encl),determinant='exactly 1 by Liouville formula')
def policies():
 p=F(247731,250000);s=F(999,1000);f=F(1,1000);eps=F(1,10**6);rows=[]
 for M in [10**3,10**6,10**9,10**12]:
  best=None
  for m in range(1,13):
   g=p*s**m
   for K in range(1,31):
    b=(1-p)*f**m/g+(1-g)**K;d=(eps/M-b)/(K*m)
    if d>0 and (best is None or d>best[0]):best=(d,m,K,b,g)
  d,m,K,b,g=best;assert M*(b+K*m*d)==eps
  rows.append(dict(M=M,m=m,K=K,ideal_cell_failure_upper=float(b),max_half_diamond_per_readout=float(d),max_half_diamond_exact=str(d),expected_attempts_upper=float((1-(1-g)**K)/g),max_total_readouts=M*m*K,target_all_success_lower=float(1-eps)))
 return rows
out=dict(floquet=[floquet(I('.45')),floquet(I('-.45'))],synthetic_instrument_budgets=policies());(D/'v4_device_certificate.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
