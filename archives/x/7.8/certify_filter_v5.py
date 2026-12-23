#!/usr/bin/env python3
"""Interval certificate for a fixed reciprocal rational filter, plus sideband moment tail."""
import json, sys, platform
from pathlib import Path
import mpmath as mp
iv=mp.iv; iv.dps=45
I=lambda x:iv.mpf(str(x))
ROOT=Path(__file__).resolve().parent
kb=I('1.380649e-23'); e=I('1.602176634e-19'); h=I('6.62607015e-34'); c=I(299792458); kev=kb/e
lo=I('.30'); hi=I('.35'); W=hi-lo; B=I('.8'); rho=I('.77'); mu=I('.162'); E0=I('.325'); b=B*W/(iv.pi*(1-iv.sqrt(1-rho)))
C=e**2*I('1e14')*W/(2*iv.pi*h)
N=4096; jall=I(0); qall=I(0)
# Endpoints are rational; iv representation contains each full cell.
for i in range(N):
    l=lo+W*I(i)/N; u=lo+W*I(i+1)/N; E=iv.mpf([l.a,u.b]);
    tau=rho*(b*E)**2/((E**2-E0**2)**2+(b*E)**2)
    j=1/(iv.exp(E/(kev*1000))-1)-1/(iv.exp((E-mu)/(kev*300))-1)
    assert j.a>0
    jall+=j*tau/N; qall+=E*j*tau/N
P=C*mu*(jall-I('1e-6')*(iv.exp(mu/(kev*300))-1))-500
Q=C*qall+10000
eta=P/Q
# Independent-boson LO quantum, 973 cm^-1 at 400K (same V4 parameters).
Elo=h*c*I(97300); nb=1/(iv.exp(Elo/(kb*400))-1); lp=1+nb; lm=nb; M=12
bound=I(0)
for z in [I(12),1/I(500)]:
    G=iv.exp(lp*(z-1)+lm*(1/z-1));
    f=z**(-M-1) if z.a>1 else z**(M+1)
    bound+=(lp*z+lm/z)*G*f
# Enclose numeric endpoints in decimal by rounding outward to fixed units.
import math
pair=lambda v,scale:[math.floor(float(v.a)*scale-1e-8)/scale,math.ceil(float(v.b)*scale+1e-8)/scale]
out={'scope':'fixed passive reciprocal rational comparator and local independent-boson moment tail','parameters':{'rho':'0.77','mu_eV':'0.162','E0_eV':'0.325','normalized_global_log_budget':'0.8 exactly by analytic identity'},'cells':N,'b_eV':pair(b,1e9),'power_W_m2':pair(P,1),'heat_W_m2':pair(Q,1),'efficiency':pair(eta,1e6),'ratio_to_relaxed_upper':pair(P/I(57425),1e6),'energy_weighted_sideband_tail_quanta_upper':float(bound.b)*1.00000001,'energy_weighted_sideband_tail_J_upper':float((bound*Elo).b)*1.00000001,'arithmetic':'mpmath.iv 45 decimal digits; reported decimal enclosures are conservatively rounded','environment':{'python':sys.version,'mpmath':mp.__version__,'platform':platform.platform()}}
(ROOT/'filter_certificate_v5.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
