#!/usr/bin/env python3
"""Finite perfectly-coupled shunt compensation and uncompensated series comparison.
Lumped model only: no claim of k=1 physical implementation or full-wave validation."""
from pathlib import Path
import json,csv,math, numpy as np
P=Path(__file__).resolve().parent;rows=list(csv.DictReader(open(P/'robust_filter.csv')));n=1/8;g=1.4;R=50;B=80e6;Cf=g/(R*2*math.pi*B);Ls=R*g/(2*math.pi*B);G=1e-5;freq=np.linspace(4.900013,7.199987,23001)*1e9;s=2j*np.pi*freq;out=[];lines=['* R10 finite perfect-coupling shunt compensation (k=1 idealized, not SPICE-run)','* Each subcircuit replaces only the ideal shunt of R09. The series filter still requires separate validation.']
for row in rows:
 j=int(row['tone']);f=float(row['fr_GHz'])*1e9;Lf=1/((2*np.pi*f)**2*Cf);Lp=2*Lf;Lsec=Lp/n**2;M=math.sqrt(Lp*Lsec);Cload=n*n*Cf;Gload=n*n*G;Lload=2*Lf/n**2;Yload=Gload+s*Cload+1/(s*Lload);Zload=1/Yload
 Zin=s*Lp-(s*M)**2/(s*Lsec+Zload);Ycalc=1/Zin;Ytarget=G+s*Cf+1/(s*Lf);err=float(np.max(abs(Ycalc-Ytarget)/np.maximum(abs(Ytarget),1e-5)))
 X=2*np.pi*Ls*(f*f/4.9e9-4.9e9);series={str(l):float(X/abs(2*np.pi*4.9e9*l*1e-6-X)) for l in [.1,1.,10.,20.]}
 out.append(dict(tone=j,fr_GHz=f/1e9,Lp_nH=Lp*1e9,Lsec_nH=Lsec*1e9,Lload_nH=Lload*1e9,Cload_pF=Cload*1e12,Rload_ohm=1/Gload,shunt_relative_error=err,series_relative_error_at_4p9GHz_by_Lp_uH=series))
 lines.extend([f'.subckt R10_SHUNT{j} b ref',f'LPRI b ref {Lp:.16g}',f'LSEC sec ref {Lsec:.16g}','K1 LPRI LSEC 1',f'LL sec ref {Lload:.16g}',f'CL sec ref {Cload:.16g}',f'RL sec ref {1/Gload:.16g}',f'.ends R10_SHUNT{j}'])
(P/'r10_finite_shunt.cir').write_text('\n'.join(lines)+'\n');(P/'r10_transformer.json').write_text(json.dumps(dict(tones=out,frequency_samples=len(freq),max_relative_error=max(x['shunt_relative_error'] for x in out),scope='Exact k=1 finite inductance identity; floating-point coupled-coil comparison. No physical transformer or SPICE execution.'),indent=2));print('max shunt relative error',max(x['shunt_relative_error'] for x in out))
