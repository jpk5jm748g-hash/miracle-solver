#!/usr/bin/env python3
"""R5 publication figures from the machine-readable verification output."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from verify_r5 import coeff
ROOT=Path(__file__).resolve().parents[1]
r=json.loads((ROOT/'results'/'verification_r5.json').read_text())
fd=ROOT/'figures';fd.mkdir(exist_ok=True)
js=np.linspace(0,1.,201);j=r['reference_j_plus']
fig,ax=plt.subplots(figsize=(7.0,4.4))
ax.plot(js,[coeff(j,e,old=True) for e in js],label=r'R4 conservative local norm $j+\sqrt{2}\epsilon$',linestyle='--')
ax.plot(js,[coeff(j,e) for e in js],label=r'R5 exact unitary local norm $j+\epsilon$')
ax.axvline(r['odd_local_norm_epsilon'],ls=':',lw=1,label=r'verified disordered ring $\epsilon$')
ax.set(xlabel=r'Maximum exchange-odd rung strength $\epsilon$',ylabel=r'Heating-rate coefficient $C$')
ax.legend(fontsize=8);ax.grid(alpha=.2);fig.tight_layout();fig.savefig(fd/'r5_bound_improvement.png',dpi=180);plt.close(fig)

fig,ax=plt.subplots(figsize=(7.,4.4))
omega=[entry['omega'] for entry in r['scan']]
observed=[entry['cycles'][0]['abs_reference_energy_density_drift'] for entry in r['scan']]
bounds=[entry['cycles'][0]['proven_bound'] for entry in r['scan']]
ax.loglog(omega,observed,marker='o',label='One-cycle numerical reference-energy drift')
ax.loglog(omega,bounds,marker='s',linestyle='--',label=r'R5 certified $C_5 T^3$ upper bound')
ax.set(xlabel=r'Drive frequency $\omega$',ylabel=r'Absolute rung energy-density change')
ax.grid(alpha=.3,which='both');ax.legend(fontsize=8);fig.tight_layout();fig.savefig(fd/'r5_disordered_echo.png',dpi=180);plt.close(fig)
print('R5 figures PASS')
