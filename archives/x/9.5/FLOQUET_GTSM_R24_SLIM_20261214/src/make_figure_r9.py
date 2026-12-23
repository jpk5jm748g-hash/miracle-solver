#!/usr/bin/env python3
"""Reproduce the finite L=3 R9 energy-density leakage figure."""
from pathlib import Path
import json
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parents[1]
data=json.loads((root/'results/verification_r9.json').read_text())['sharp_leakage']
t=data['times']; y=data['drift_abs_density']; c=data['density_drift_bound_coefficient']
fig,ax=plt.subplots(figsize=(6.3,3.65))
ax.plot(t,y,label='Exact master-equation evolution (numerical)')
ax.plot(t,[c*s for s in t],linestyle='--',label='Proved all-state bound 0.4082 t')
ax.set(xlabel='Time (inverse Hamiltonian units)',ylabel='Absolute logical-energy density drift',title='R9: sharp initial leakage slope and global envelope')
ax.legend(loc='upper left',fontsize=8)
ax.grid(alpha=0.2)
fig.tight_layout()
path=root/'figures/r9_sharp_leakage.png'
fig.savefig(path,dpi=180)
print(path)
