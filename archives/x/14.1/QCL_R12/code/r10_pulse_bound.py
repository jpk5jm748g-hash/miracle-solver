"""Exact rational comparison bound for a periodic square pulse.
Declared active + substrate conduction domain, positive Robin/interface resistances,
bath boundary; other heat paths are not credited. No calibrated physical property claim.
"""
from fractions import Fraction as Q
from pathlib import Path
import json
D=Path(__file__).resolve().parents[1]/'data'
q=lambda v:Q(str(v)); um=q(1e-6);P=q(.001);J=q(5e7);tau=q(1e-7)
rows=[]
for name,t0,ka,ks,Ca,Cs,rb,V,Ts,Tmax,w,l,contact_area in [('THz',7.12467,3,20,400000,400000,5e-8,20,77,150,14,250,3250),('midIR',3.588,20,30,1200000,1200000,5e-8,35,275,400,12,3000,29900)]:
 t=q(t0)*um;H=150*um;ka=q(ka);ks=q(ks);Ca=q(Ca);Cs=q(Cs);rb=q(rb);V=q(V);M=J*V/(t*Ca)
 # stationary comparison for source C*M everywhere, a supersolution even on ridge-only geometry
 U=M*(Ca*t*t/(2*ka)+rb*Ca*t+(Ca*t*H+Cs*H*H/2)/ks)
 rate=M+U/P;peak=Ts+tau*rate;limit=(Tmax-Ts)/rate;I=J*q(contact_area)*um**2;I_guard=I/q(1.25)
 rows.append(dict(tag=name,M_K_s=float(M),U_K=float(U),peak_bound_K=float(peak),peak_bound_exact=str(peak),pulse_limit_s=float(limit),pulse_limit_exact=str(limit),I_contact_A=float(I),I_guard_A=float(I_guard),power_guard_W=float(I_guard*V),pulse_J_limit_A_m2=float(J),period_s=float(P),on_s=float(tau),peak_limit_K=Tmax,passes=peak<Tmax,model='uniform heat-rate upper bound; 1.25 assumed current-crowding allowance; requires qualification'))
 assert peak<Tmax and tau<limit and I_guard<I
(D/'r10_pulse_bound.json').write_text(json.dumps(rows,indent=2));print(json.dumps(rows,indent=2))
