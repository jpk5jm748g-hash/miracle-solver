"""Coupled three-axis reference PI stability, ramp stress and ABBA readout.
Exact rational positive-real boundary certificate; numerical saturated ODE stress cases.
No vendor SPICE, field measurement, or hardware validation.
"""
import json, math, itertools, csv, sys, platform
from pathlib import Path
from fractions import Fraction as F
import numpy as np
import scipy
from scipy.integrate import solve_ivp
from scipy.linalg import eigvals
from r11_order3 import sqrtup
h=json.load(open('r13_hardware.json')); rows=h['rows']; fr=lambda x:F(str(x)); ta=F(20,10**6);ts=F(40,10**6)
Rlo=[fr(r['R_range_ohm'][0]) for r in rows];Rhi=[fr(r['R_range_ohm'][1]) for r in rows];Llo=[fr(r['L_range_H'][0]) for r in rows];Lhi=[fr(r['L_range_H'][1]) for r in rows];Kp=[F(r['Rf_ohm'],10000) for r in rows];Ki=[1/(F(10000)*fr(r['Cf_F'])) for r in rows];Kpu=[q*F(102,100) for q in Kp];Kiu=[q*F(102,100) for q in Ki]
# Re C(iw) >= -Ki*(ta+ts)-Kp/4 for any real nonzero w.
margin=[r-k*(ta+ts)-p/4 for r,k,p in zip(Rlo,Kiu,Kpu)];assert min(margin)>0
voltage=[r/2+sum(sqrtup(a*b) for b in Lhi)/2 for r,a in zip(Rhi,Lhi)];assert max(voltage)<22

def mat(R,L,kp,ki,a,b):
 Z=np.zeros((3,3));I=np.eye(3);Linv=np.linalg.inv(L);D=np.diag
 return np.block([[-Linv@D(R),Z,Linv,Z],[Z,Z,Z,-D(ki)],[Z,D(1/a),-D(1/a),-D(kp/a)],[D(1/b),Z,Z,-D(1/b)]])
# Coupling matrices strictly positive definite: convex rank-one plus identity; sign patterns cover +/- mutual.
patterns=[np.eye(3)]+[(1-q)*np.eye(3)+q*np.outer(s,s) for q in (.3,.75,.95) for s in ([1,1,1],[1,1,-1],[1,-1,1],[1,-1,-1])]
# 13 mutual patterns x two R,L extremes x two finite-pole extremes x two controller extremes.
lin=[];ramp=[]
for j,C in enumerate(patterns):
 for hot,slow,high in itertools.product([0,1],repeat=3):
  R=np.array(list(map(float,Rhi if hot else Rlo)));ld=np.array(list(map(float,Lhi if hot else Llo)));L=np.sqrt(ld[:,None]*ld[None,:])*C;kp=np.array(list(map(float,Kp)))*(.98+.04*high);ki=np.array(list(map(float,Ki)))*(.98+.04*high);a=np.full(3,20e-6 if slow else 2e-6);b=np.full(3,40e-6 if slow else 5e-6)
  re=float(max(eigvals(mat(R,L,kp,ki,a,b)).real));assert re<0;lin.append(dict(pattern=j,hot=hot,slow=slow,high=high,minimum_L_eigenvalue_H=float(min(np.linalg.eigvalsh(L))),max_pole_real_s_1=re))
 # 2 x 4 simultaneous reversals for each pattern: finite poles, antiwindup, voltage clamp.
 for hot,sign in itertools.product([0,1],[[1,1,1],[1,1,-1],[1,-1,1],[1,-1,-1]]):
  R=np.array(list(map(float,Rhi if hot else Rlo)));ld=np.array(list(map(float,Lhi if hot else Llo)));L=np.sqrt(ld[:,None]*ld[None,:])*C;Li=np.linalg.inv(L);kp=np.array(list(map(float,Kp)));ki=np.array(list(map(float,Ki)));sg=np.asarray(sign);a=20e-6;b=40e-6;init=-sg*.5
  def fun(t,x):
   i,z,u,y=np.split(x,4);goal=sg*min(.5,-.5+.5*t);err=goal-y;raw=kp*err+z;v=np.clip(raw,-22,22);return np.r_[Li@(u-R*i),ki*err+200*(v-raw),(v-u)/a,(i-y)/b]
  sol=solve_ivp(fun,(0,2.25),np.r_[init,R*init,R*init,init],method='LSODA',rtol=2e-9,atol=2e-11,t_eval=np.linspace(0,2.25,901));assert sol.success
  ramp.append(dict(pattern=j,hot=hot,sign=''.join('+' if s>0 else '-' for s in sg),max_current_A=float(np.max(abs(sol.y[:3]))),max_voltage_V=float(np.max(abs(sol.y[6:9]))),end_error_A=float(np.max(abs(sol.y[:3,-1]-.5*sg)))))
# ABBA: A,B,B,A weights (-1,1,1,-1)/2, returns B-A; linear drift cancels.
# For uniform times 0,h,2h,3h, Peano kernel is negative, integral abs = h^2.
# Exact curvature bound follows from difference of adjacent first differences.
w=[F(-1,2),F(1,2),F(1,2),F(-1,2)];assert sum(w)==sum(i*q for i,q in enumerate(w))==0;assert sum(i*i*q for i,q in enumerate(w))==-2
# Example of drift allocation in field nT or readout probability units as appropriate.
# Field monitor: 0.1 nT/s^2 curvature acceptance, 1 s spacing -> 0.1 nT differential bias.
# This allocation is additional operational qualification, not added to static center budget.
for name,rs in [('r14_coupled_linear.csv',lin),('r14_coupled_ramp.csv',ramp)]:
 with open(name,'w') as f:wr=csv.DictWriter(f,fieldnames=list(rs[0]));wr.writeheader();wr.writerows(rs)
out=dict(positive_real_margin_ohm_lower=list(map(float,margin)),voltage_desired_slew_upper_V=list(map(float,voltage)),linear_cases=len(lin),worst_sampled_pole_real_s_1=max(a['max_pole_real_s_1'] for a in lin),ramp_cases=len(ramp),max_sampled_current_A=max(a['max_current_A'] for a in ramp),max_sampled_voltage_V=max(a['max_voltage_V'] for a in ramp),max_sampled_endpoint_error_A=max(a['end_error_A'] for a in ramp),abba_weights=list(map(float,w)),abba_curvature_bias_coefficient=1,abba_example_h_s=1,abba_example_curvature_nT_s2=.1,abba_example_bias_nT=.1,python=sys.version,numpy=np.__version__,scipy=scipy.__version__,status='exact small-signal coupled stability for SPD L and declared two poles; numerical saturated ramps; no measured or vendor model certification')
Path('r14_coupled.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2),flush=True)
