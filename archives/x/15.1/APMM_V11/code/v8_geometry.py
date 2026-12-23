#!/usr/bin/env python3
"""Unscreened neutral/dipole-free periodic Coulomb bound; solid-torus thermal barrier.
All example dimensions and material values are declared, not measured."""
from mpmath import iv
from fractions import Fraction as F
from pathlib import Path
import json
iv.dps=45;I=iv.mpf;D=Path(__file__).resolve().parents[1]/'data'
# infinity-norm shells: 24m²+2; sum n=1..100 plus monotone tail integral, exact rational
N=100;S=sum((F(24,m**3)+F(2,m**5)) for m in range(1,N+1))+F(12,N**2)+F(1,2*N**4)
Siv=I(S.numerator)/S.denominator;assert Siv.b<33
# Coulomb eV*m per elementary-charge squared and hbar eV*s (conservative exact intervals)
ke=I(['1.4399645e-9','1.4399650e-9']);hbar=I(['6.5821195e-16','6.5821197e-16']);Q=I(10);a=I('2e-9');T=I('2e-12');M=I(10**12)
rows=[]
for d in ('1e-4','3e-4','1e-3'):
    s=I(d);incident=51*Siv*ke*Q**2*a**4/(s-2*a)**5;err=M*T*incident/(2*hbar)
    rows.append(dict(pitch_m=d,incident_energy_upper_eV=str(incident.b),global_unitary_norm_error_upper=str(err.b)))
# Solve sufficient pitch bound algebraically, taking outward rounding of all constants.
eps=I('1e-6');dreq=2*a+iv.exp(iv.ln(M*T*51*Siv*ke*Q**2*a**4/(2*hbar*eps))/5)
# Exact torus current J=C/r, thermal barrier with isothermal boundary.
R=I('.001');b=I('.0001');rho=I('1.7e-8');k=I('400');delta=b*b/(R+iv.sqrt(R*R-b*b));res=rho/delta;rows2=[]
for amps in ('.001','1'):
    cur=I(amps);C=cur/(2*iv.pi*delta);qmax=rho*C*C/(R-b)**2;B=qmax/(2*k*(3-R/(R-b)));rise=B*b*b
    rows2.append(dict(current_A=amps,Joule_W=str((res*cur**2)),peak_volumetric_heat_upper_Wm3=str(qmax.b),temperature_rise_upper_K=str(rise.b)))
out=dict(coulomb_lattice=dict(shell_sum_exact_upper=str(S),shell_sum_upper=str(Siv.b),rows=rows,sufficient_pitch_for_1e_6_norm_error_m=str(dreq.b),scope='pointwise neutral and zero dipole, compact charges total variation <=10e in radius 2 nm; pairwise multiplication interaction, periodic images, 2 ps; no real compensation design'),solid_torus=dict(R_m='.001',a_m='.0001',rho_ohm_m='1.7e-8',thermal_conductivity_W_mK='400',rows=rows2,scope='impressed optimal Ohmic current, constant material coefficients, isothermal boundary; not actual cooling or RF hardware'))
(D/'v8_geometry.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
