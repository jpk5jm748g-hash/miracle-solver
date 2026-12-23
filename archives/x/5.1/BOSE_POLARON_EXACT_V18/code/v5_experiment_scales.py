#!/usr/bin/env python3
"""Unit conversion of published approximate Fig. 1 densities/temperatures, not a fit."""
from math import pi,sqrt
import json
from pathlib import Path
h=6.62607015e-34; hb=h/(2*pi); kb=1.380649e-23; m=38.9637064864*1.66053906660e-27; a0=5.29177210903e-11
out=[]
for label,n,T in [('BEC',12,None),('near Tc',5,130),('4Tc',1.7,260)]:
 rho=n*1e18;k=(6*pi*pi*rho)**(1/3); en=hb*hb*k*k/(2*m)
 out.append({'bath':label,'n_um^-3':n,'T_nK':T,'kn_um^-1':k*1e-6,'En_over_h_kHz':en/h/1000,'kn_ab':k*20*a0,'n_lambda_T^3':None if T is None else rho*(h/sqrt(2*pi*m*kb*T*1e-9))**3})
p=Path(__file__).resolve().parents[1]/'verification/v5/experiment_scales.json';p.write_text(json.dumps(out,indent=2)+'\n');print(p.read_text())
