#!/usr/bin/env python3
"""Internal rational chain certificate and analytic pump-loss converse evaluation."""
from pathlib import Path
import json,math,platform
import numpy as np
from scipy.optimize import differential_evolution,brentq
from scipy.integrate import quad
ROOT=Path(__file__).resolve().parents[1]
# reuse V8 definitions, not its pump computations
exec((ROOT/'code/verify_v8.py').read_text().split('rows=[cert(')[0])
old=json.loads((ROOT/'data/results_v8.json').read_text());f=np.linspace(0,5,257);ii=.1
out=[]
for o in old['band'][:2]:
 a=o['a'];nu=o['noise_budget']
 for degree in [5,6]:
  def objective(x):
   b=x[0];links=np.r_[20.,x[1:]];d0=np.ones_like(f,dtype=complex);d1=a-1j*f
   for k,L in enumerate(links):d0,d1=d1,((b if k==len(links)-1 else ii)-1j*f)*d1+L**2*d0
   return -float(np.min(4*(a-ii)*(b-ii)*np.prod(links**2)/abs(d1)**2))
  sol=differential_evolution(objective,[(.101,45)]+[(.1,32)]*(degree-2),seed=1700+degree,popsize=9,maxiter=180,tol=1e-7,polish=True)
  x=[f'{v:.6f}' for v in sol.x];r=cert(str(a),x[0],['20']+x[1:],str(nu));r.update(V8_eta_lower=o['eta_lower'],search_success=bool(sol.success),search_evaluations=sol.nfev);out.append(r)
  print('BAND',degree,nu,r['eta_lower'],flush=True)
# Concave moment bound: theta'=g sqrt(1+(M-1) exp(-kp t)) upper.
g=.10212;i=.1;kp=.2;pumps=[]
for row in old['pumps']:
 M=row['M']
 def angle(t):return g*quad(lambda s:math.sqrt(1+(M-1)*math.exp(-kp*s)),0,t,epsabs=1e-12)[0]
 def upper(t):return math.exp(-2*i*t)*math.sin(min(angle(t),math.pi/2))**2
 def der(t):return g*math.sqrt(1+(M-1)*math.exp(-kp*t))/math.tan(angle(t))-i
 ts=brentq(lambda t:angle(t)-math.pi/2,0,math.pi/(2*g)+1);opt=brentq(der,1e-14,ts-1e-12,xtol=1e-14);u=upper(opt)
 assert u<=row['universal_upper']+1e-12 and u>=row['eta']-1e-9
 pumps.append(dict(M=M,trial_eta=row['eta'],old_upper=row['universal_upper'],new_upper=u,t_ns=opt*1000/(2*math.pi),gap=u-row['eta'],gap_reduction=1-(u-row['eta'])/(row['universal_upper']-row['eta'])))
thermal=[]
for r in old['thermal_rail']:
 d=r['d'];q=r['success'];v=r['depolarizing_visibility'];f0=v+(1-v)/d**2;m=2*q*f0-(2*q+(d-1)*min(2*q,1))/d
 thermal.append(dict(d=d,q=q,v=v,F=f0,antidegradable=m<=0,margin=m))
# Material sensitivity with equal pump and optical signal internal Q, 100 nW, g0=1 kHz.
h_si=6.62607015e-34;fo=299792458./1550e-9;fm=5e9;fp=fo-fm;P=100e-9;g0=2*math.pi*1000;mat=[]
for Qo in [1e6,1e7,1e8,1e9]:
 for Qm in [25000,1e5]:
  io=math.pi*fo/Qo;im=math.pi*fm/Qm;kpi=2*math.pi*fp/Qo;Jsi=g0*math.sqrt(P/(h_si*fp*kpi));C=Jsi**2/(io*im);eta=C/(math.sqrt(1+C)+1)**2
  mat.append(dict(Qo=Qo,Qm=Qm,eta_upper=eta,J_Hz=Jsi/(2*math.pi)))
result=dict(version='V9',python=platform.python_version(),band=out,pump=pumps,logical=thermal,material=mat,scope='rational fixed-design certificates; analytic upper floating evaluation; no device measurement')
(ROOT/'data/results_v9.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
