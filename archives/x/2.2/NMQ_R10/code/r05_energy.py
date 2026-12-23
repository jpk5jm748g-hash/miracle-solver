#!/usr/bin/env python3
"""Exact finite-Fourier drive minimum resistive energy for an X gate."""
from fractions import Fraction as Q
from pathlib import Path
import json,csv
root=Path(__file__).resolve().parents[1]
# Illustrative calibrated voltage-to-Rabi scale kappa = pi*1e9 rad/(V s).
T=Q(1,10**7);R=Q(50);A=Q(1,10**9);a=A/T
rows=[]
for K in range(1,65):
 cos=[-a/K]*K;sin=[Q(0)]*K
 assert a+sum(cos)==0 and a*T==A
 E=T/R*(a*a+sum(c*c+b*b for c,b in zip(cos,sin))/2)
 assert E==A*A/(R*T)*(1+Q(1,2*K))
 rows.append({'harmonics':K,'energy_joule':str(E),'energy_pJ':float(E*10**12),'max_voltage_bound_V':str(2*a),'periodic_bandwidth_Hz':str(K/T),'cos_coefficient_V':str(cos[0])})
(root/'data/r05_energy_certificate.json').write_text(json.dumps({'T_s':str(T),'R_ohm':str(R),'area_V_s':str(A),'kappa_rad_per_V_s':'pi*10^9','ideal_dc_energy_joule':str(A*A/(R*T)),'rows':rows},indent=2)+'\n')
print('K=1,4,16,64 energy (pJ):',[rows[k-1]['energy_pJ'] for k in [1,4,16,64]])
