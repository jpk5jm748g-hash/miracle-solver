#!/usr/bin/env python3
"""R4 figures from saved, reproducible numeric records; no curve fitting."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parents[1]
data=json.loads((P/'results/verification_r4.json').read_text())
rows=data['frequency_scan']
omega=np.array([r['omega'] for r in rows]);T=np.array([r['period'] for r in rows]);L=data['L']
obs=np.array([r['cycles'][0]['energy_density_change'] for r in rows])
bnd=np.array([r['cycles'][0]['proved_upper'] for r in rows])
bare=np.array([r['bare_one_cycle_energy_density_change'] for r in rows])
plt.figure(figsize=(7.0,4.6))
plt.loglog(omega,obs/T,'o-',label='continuous exchange-loop: actual |dE|/(L T)')
plt.loglog(omega,bare/T,'s--',label='static perturbation, no echo: diagnostic')
plt.loglog(omega,bnd/T,'^-',label='rigorous all-state upper bound C4 T^2')
plt.xlabel('driving frequency omega');plt.ylabel('one-cycle energy-density drift rate')
plt.title('R4: finite-amplitude palindromic exchange loop')
plt.grid(True,which='both',alpha=.25)
plt.legend(fontsize=8,loc='best')
plt.tight_layout();plt.savefig(P/'figures'/'continuous_echo_r4.png',dpi=200);plt.close()
plt.figure(figsize=(7.0,3.9))
xs=np.linspace(0,1,401)
ths=np.where(xs<=.5,4*np.pi*xs,4*np.pi*(1-xs))
plt.plot(xs,ths/np.pi,label='theta/pi')
plt.plot(xs,np.cos(ths),label='cos theta')
plt.plot(xs,np.sin(ths),label='sin theta')
plt.axvline(.5,linewidth=.7,linestyle=':')
plt.xlabel('fraction of period t/T');plt.ylabel('dimensionless phase/profile')
plt.title('Exact continuous sweep: 0 to 2pi to 0')
plt.legend(ncol=3,fontsize=8);plt.grid(True,alpha=.25)
plt.tight_layout();plt.savefig(P/'figures'/'control_loop_r4.png',dpi=200);plt.close()
print('Saved R4 figures')
