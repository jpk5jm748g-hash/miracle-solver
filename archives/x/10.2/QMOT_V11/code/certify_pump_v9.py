#!/usr/bin/env python3
"""Outward interval evaluation of analytic pump-loss upper, not ODE lower."""
from pathlib import Path
import json, math
import mpmath as mp
R=Path(__file__).resolve().parents[1]; x=json.loads((R/'data/results_v9.json').read_text());mp.iv.dps=60;I=mp.iv.mpf;g=I('.10212');i=I('.1');k=I('.2');rows=[]
for r in x['pump'][1:]:
 M=r['M'];u0=mp.iv.sqrt(I(M))
 def u(t):return mp.iv.sqrt(1+(M-1)*mp.iv.exp(-k*t))
 def angle(t):
  a=u(t);return 2*g/k*(u0-a+mp.iv.ln((u0-1)*(a+1)/((u0+1)*(a-1)))/2)
 def der(t):
  s=angle(t);return g*u(t)*mp.iv.cos(s)-i*mp.iv.sin(s)
 t=r['t_ns']*2*math.pi/1000;lo=I(format(t-1e-10,'.16f'));hi=I(format(t+1e-10,'.16f'));assert der(lo).a>0 and der(hi).b<0
 assert angle(hi).b < mp.iv.pi.a/2
 # Monotone factors in root interval give enclosure of max.
 low=mp.iv.exp(-2*i*hi)*mp.iv.sin(angle(lo))**2;upp=mp.iv.exp(-2*i*lo)*mp.iv.sin(angle(hi))**2
 # print conservative 12-decimal bounds by outward padding of endpoint conversion
 ul=math.ceil(float(upp.b)*1e12+1)/1e12;ll=math.floor(float(low.a)*1e12-1)/1e12
 assert I(str(ul)).a>=upp.b and I(str(ll)).b<=low.a
 rows.append(dict(M=M,t_lo=str(lo),t_hi=str(hi),der_lo=str(der(lo)),der_hi=str(der(hi)),upper_max_lower=ll,upper_max_upper=ul,raw_lower=str(low),raw_upper=str(upp)))
 print(M,ll,ul)
(R/'data/pump_upper_interval_v9.json').write_text(json.dumps(dict(method='mpmath.iv 60 decimal digits; certified root bracket and monotone factor enclosure for analytic upper',rows=rows),indent=2)+'\n')
