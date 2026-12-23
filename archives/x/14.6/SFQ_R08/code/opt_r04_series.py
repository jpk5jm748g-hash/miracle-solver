"""Certified optimum in a fixed normalized series stack, not a foundry PDK.
Model probability is the R02 sufficient bound; objective is nominal shunt heat.
"""
import json
from pathlib import Path
from mpmath import iv
iv.dps=55; I=iv.mpf
ROOT=Path(__file__).resolve().parents[1]
a=I('6.62607015e-34')/(4*iv.pi*I('1.602176634e-19'));kb=I('1.380649e-23');T=I('4.2');beta=I('.5')
S=I('.5');H=I(63);r=I('.68');R=I('1.55');D=I('2.08');mu=I('.733');q=I('.64');ell=I('.414');lo=I('.395');hi=I('.628');c=I('.078')
Vtheta=4*(iv.exp(2*mu*S)-1)/(2*mu);ltheta=(1-q)/(2*Vtheta)
A=[ltheta*(-R**2+iv.exp(2*mu*S)*r**2/q),R**2/2-1+iv.cos(D),-ell*lo*r*r+ell*hi*R**2*iv.exp(-c*H)]
B=[-iv.ln(q)/2,H/beta,2*ell/c*(1-iv.exp(-c*H))]
assert all(z.b<0 for z in A)
N=3;goal=I('1e-12')
def p(i):
 theta=kb*T/(a*i);return N*sum((iv.exp(x/theta+y) for x,y in zip(A,B)),I(0))
# rational nanampere search yields adjacent 1 nA lattice bounds on the unique real root.
L=1;U=1000000
assert p(I(L)*I('1e-9')).a>goal.b and p(I(U)*I('1e-9')).b<goal.a
while U-L>1:
 m=(L+U)//2;v=p(I(m)*I('1e-9'))
 if v.a>goal.b:L=m
 elif v.b<goal.a:U=m
 else:raise RuntimeError('ambiguous interval')
loi=I(L)*I('1e-9');ihi=I(U)*I('1e-9');istar=I([loi.a,ihi.b]);rate_const=I(3)*iv.pi/S
# Max ideal source stack compliance 3 mV; illustrative R, C limits.
Vc=I('.003')/(N*rate_const);Rsh=Vc/ihi;C=beta*a*ihi/Vc**2
assert Rsh.a>I('.25').b and Rsh.b<I(1).a and C.a>I('1e-12').b and C.b<I('1e-11').a
# Continuous optimum interval also fits constraints. Thus it minimizes the nominal
# heat and capacitance proxy simultaneously, and attains the speed cap.
Rstar=Vc/istar;Cstar=beta*a*istar/Vc**2;assert Rstar.a>I('.25').b and Rstar.b<I(1).a and Cstar.a>I('1e-12').b and Cstar.b<I('1e-11').a
freq=Vc/(a*(S+H));heat=N*a*ihi*24*iv.pi**2/(5*S)
result={'root_Ic_A_bracket':str(istar),'chosen_Ic_A':str(ihi),'p_at_lower':str(p(loi)),'p_at_upper':str(p(ihi)),'nominal_heat_J':str(heat),'nominal_carnot_wall_J':str(heat*300/T),'frequency_Hz':str(freq),'characteristic_V':str(Vc),'R_ohm':str(Rsh),'C_F':str(C),'relative_nominal_heat_vs_100uA':str(ihi/I('.0001')),'scope':'Exact sufficient-probability root and nominal heat/maximum frequency optimum within fixed normalized 3-series model and explicit illustrative compliance, R and C box; no actual processor or bath cost optimum.'}
(ROOT/'data/r04_series_opt.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
