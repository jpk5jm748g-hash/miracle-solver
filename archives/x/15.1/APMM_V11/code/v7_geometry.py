#!/usr/bin/env python3
"""Periodic Gaussian crosstalk and steady solid-torus Joule optimum; ideal contracts."""
from mpmath import iv
from pathlib import Path
import json
iv.dps=45;I=iv.mpf;D=Path(__file__).resolve().parents[1]/'data'
rows=[]
for ratio in (6,10):
    q=iv.exp(-I(ratio)**2/2);v=2*q/(1-q);bound=3*v+3*v*v+v**3
    rows.append(dict(spacing_over_sigma=ratio,incident_norm_over_J_upper=str(bound.b),system_error_1e12_JT_over_hbar_1_upper=str((I(10**12)*bound).b)))
R=I('.001');a=I('.0001');rho=I('1.7e-8');current=I('.001');delta=a*a/(R+iv.sqrt(R*R-a*a));res=rho/delta;P=res*current**2
out=dict(periodic_Gaussian=rows,solid_torus=dict(major_m=str(R),minor_m=str(a),resistivity_ohm_m=str(rho),current_A=str(current),resistance_ohm=str(res),minimum_Joule_W=str(P)),scope='Gaussian screened pair norm only, and steady Ohmic current in a solid torus with an impressed source; no real device calibration')
(D/'v7_geometry.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
