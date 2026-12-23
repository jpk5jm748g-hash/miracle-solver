#!/usr/bin/env python3
"""Reproduce QSI-23 rigorous envelopes and an exactly solvable dimer spectrum.
The dimer delta peak is displayed using explicit normalized Gaussian smoothing,
not confused with a physical linewidth or real experiment.
"""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
root=Path(__file__).resolve().parent
out=root/'figures';out.mkdir(exist_ok=True)
qa=np.linspace(0,0.8,500)
m=1.5*qa**2
fig,ax=plt.subplots(figsize=(7.3,4.2))
ax.plot(qa,m,label=r'First moment: $m_1^{\rm av}/J_*$',linewidth=2)
for O in (2,4,8):
    ax.plot(qa,m/O,label=rf'Tail bound: $\Omega/J_*={O}$',linestyle='--')
ax.set_xlabel(r'$|\mathbf{q}|a$')
ax.set_ylabel(r'Bound (dimensionless with stated normalizations)')
ax.set_title('Microscopic XXZ longitudinal spectral bounds (ground state)')
ax.set_ylim(bottom=0)
ax.legend(fontsize=8)
ax.grid(alpha=.25)
fig.tight_layout()
fig.savefig(out/'ward_R23_envelopes.png',dpi=185)
plt.close(fig)

E=np.linspace(0,4,600)
width=0.10
G=np.exp(-.5*((E-2)/width)**2)/(width*np.sqrt(2*np.pi))
fig,ax=plt.subplots(figsize=(7.3,4.1))
for theta in (np.pi/3, np.pi/2, np.pi):
    weight=0.5*np.sin(theta/2)**2
    ax.plot(E,weight*G,label=rf'$qa={theta/np.pi:.3g}\pi$, $m_0={weight:.3f}$')
ax.set_xlabel(r'Excitation energy $\varepsilon/J$')
ax.set_ylabel(r'Gaussian-smoothed $S(q,\varepsilon)$ ($1/J$)')
ax.set_title('Exact two-spin XXZ dimer: sole spectral line at $2J$')
ax.legend(fontsize=8)
ax.grid(alpha=.25)
fig.tight_layout()
fig.savefig(out/'ward_R23_dimer.png',dpi=185)
plt.close(fig)
print('PASS generated ward_R23_envelopes.png and ward_R23_dimer.png')
