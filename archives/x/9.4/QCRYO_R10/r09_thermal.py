#!/usr/bin/env python3
"""Analytic transient of a stated illustrative one-stage model, not a measured refrigerator."""
from pathlib import Path
import json, math
import numpy as np
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parent
D=json.load(open(P/'r09_system.json'));margin=D['facility'][0]['extra_20mK_W'];cap=.8*.95/1.05*14e-6;baseline=cap-margin;T0=.010;A=.95*14e-6/(.020**2-T0**2);c=.05;tau=c/(2*A);t=np.linspace(0,5*tau,501);out=[]
for fraction in [0,.5,1.]:
 q=baseline+fraction*margin;Tinfty=math.sqrt(T0*T0+1.05*q/A);T=np.sqrt(Tinfty**2+(T0*T0-Tinfty**2)*np.exp(-t/tau));out.append(dict(fraction=fraction,nominal_load_W=q,worst_load_W=1.05*q,equilibrium_mK=Tinfty*1e3,tau_s=tau));plt.plot(t,T*1e3,label=f'{fraction:.0%} of new margin')
plt.axhline(20,ls='--',color='gray',label='20 mK ceiling');plt.xlabel('Time after load step (s)');plt.ylabel('Mixing chamber temperature (mK)');plt.legend();plt.grid(alpha=.2);plt.tight_layout();plt.savefig(P/'figures'/'r09_thermal.pdf');plt.close();(P/'r09_thermal.json').write_text(json.dumps(dict(rows=out,scope='Illustrative single-stage A(T²-T0²), C=cT, 5% cooling decrement, 5% load increase, not coupled measured cooling map.'),indent=2));print(out)
