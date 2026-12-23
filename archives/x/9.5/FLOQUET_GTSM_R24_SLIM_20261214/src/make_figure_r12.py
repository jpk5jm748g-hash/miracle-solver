#!/usr/bin/env python3
"""Reproduce two R12 A4-safe figures. Matplotlib default color cycle is used."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parents[1]
data=json.loads((root/'results'/'verification_r12.json').read_text())
figdir=root/'figures';figdir.mkdir(exist_ok=True)
for row in data['runs']:
    L=row['n_rungs']; t=np.array(row['times']); de=np.array(row['energy_density_change'])
    fig,ax=plt.subplots(figsize=(6.7,3.15),dpi=200)
    ax.plot(t,de,linewidth=1.8,label=f'Exact {L}-rung reduced dynamics')
    ax.axhline(row['exact_log_cosh_upper_bound'],linestyle='--',linewidth=1.4,label='All-time log-cosh theorem')
    ax.axhline(row['quadratic_upper_bound'],linestyle=':',linewidth=1.4,label='Quadratic majorant')
    ax.set(xlabel='Time (dimensionless)',ylabel='Logical energy density change',xlim=(t[0],t[-1]))
    ax.grid(True,alpha=.2)
    ax.legend(loc='upper left',fontsize=8)
    fig.tight_layout()
    fig.savefig(figdir/f'r12_thermal_envelope_L{L}.png',bbox_inches='tight')
    plt.close(fig)

L=np.arange(5,150)
beta=data['runs'][0]['beta']
sigma=data['gaussian']['sigma']; x=np.log(1000)
envelope=2*beta*sigma**2*(1+2*np.sqrt(x/L)+2*x/L)
fig,ax=plt.subplots(figsize=(6.7,3.1),dpi=200)
ax.plot(L,envelope,lw=1.8,label='99.9% all-time bound')
ax.axhline(2*beta*sigma**2,linestyle='--',lw=1.3,label='Infinite-rung bound coefficient')
ax.set(xlabel='Number of rungs L',ylabel='Guaranteed maximum energy-density rise',xlim=(5,149))
ax.grid(True,alpha=.2)
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(figdir/'r12_gaussian_confidence.png',bbox_inches='tight')
plt.close(fig)
print('R12 figures generated:',list(sorted(x.name for x in figdir.glob('r12*.png'))))
