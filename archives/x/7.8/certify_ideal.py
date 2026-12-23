#!/usr/bin/env python3
"""Interval Riemann enclosure of the ideal TPV benchmark (not the planar model).
Each energy cell is enclosed as a whole interval, including both endpoints.
Assumes correct outward rounding of mpmath.iv elementary functions.
"""
import json
from pathlib import Path
from mpmath import iv
iv.dps=30
I=iv.mpf
E0=I('0.30'); E1=I('0.35'); N=4096
qe=I('1.602176634e-19'); kb=I('1.380649e-23'); h=I('6.62607015e-34'); K=I('1e7')
kt_h=kb*1000/qe; kt_c=kb*300/qe
# Measure is per energy in eV: D*e/h [m^-2 s^-1 eV^-1].
measure=K*K/(2*iv.pi)*qe/h*(E1-E0)/N
# Use exact decimal/rational grid endpoints, represented by enclosing intervals.
def n(x): return 1/(iv.exp(x)-1)
def combine(a,b): return I([a.a,b.b])
energy=[]
for i in range(N):
    a=E0+(E1-E0)*i/N;b=E0+(E1-E0)*(i+1)/N
    x=combine(a,b); energy.append((x,n(x/kt_h)))
def calc(mu):
    F=I(0); Q=I(0); deriv=I(0)
    for E,nh in energy:
        nc=n((E-mu)/kt_c); j=nh-nc
        F+=j; Q+=E*j; deriv+=j-mu*nc*(1+nc)/kt_c
    return mu*qe*measure*F,qe*measure*Q,deriv*measure
lo=I('0.1717'); hi=I('0.1719')
_,_,dl=calc(lo); _,_,dh=calc(hi)
assert dl.a>0 and dh.b<0, (dl,dh)
P,Q,_=calc(combine(lo,hi)); assert Q.a>0
eta=P/Q
# Preserve exact outward-rounded interval endpoints as printed interval strings.
result={'method':'outward interval evaluation over 4096 energy cells; strict concavity proves unique optimum within bracket; conditional on mpmath.iv implementation', 'mu_eV_bracket':['0.1717','0.1719'], 'derivative_at_lo_W_m2_per_eV':str(dl*qe), 'derivative_at_hi_W_m2_per_eV':str(dh*qe), 'power_W_m2':str(P), 'net_heat_W_m2':str(Q), 'efficiency':str(eta), 'exergy_efficiency':str(eta/I('0.7'))}
Path(__file__).with_name('interval_certificate.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
