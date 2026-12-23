#!/usr/bin/env python3
"""Plot analytic microscopic XXZ infinite-temperature energy moments (not photons)."""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
R=Path(__file__).resolve().parent
L=np.arange(2,42,dtype=float)
q=2*np.pi*np.sqrt(3)/L
m2=3*np.sin(np.pi/(2*L))**2
upper=q*q/16
fig,ax=plt.subplots(figsize=(7.3,4.65))
ax.plot(q,m2,'o-',ms=3.5,lw=1.5,label=r'Exact $\mu_2/J^2$; $h=(1,0,0)$')
ax.plot(q,upper,'--',lw=1.7,label=r'Sharp $|\mathbf{q}|^2/16$ upper envelope')
ax.set(xlabel=r'$|\mathbf{q}|$ (inverse conventional cubic unit)',ylabel=r'Infinite-$T$ energy moment $\mu_2/J^2$',title='Original microscopic XXZ: exact infinite-T second moment')
ax.legend(fontsize=9)
ax.grid(alpha=.2)
fig.tight_layout()
fig.savefig(R/'figures'/'infiniteT_R24_moment.png',dpi=195)
plt.close(fig)

# Rigorous at-least-1/8 total weight in |E| < Omega50.
om=2*np.sqrt(2*m2)
bound=q/np.sqrt(2)
fig,ax=plt.subplots(figsize=(7.3,4.65))
ax.plot(1/L,om,'o-',ms=3.5,label=r'Certified $\Omega_{50}=\sqrt{8\mu_2}$ (at least half the weight)')
ax.plot(1/L,bound,'--',label=r'Global analytic envelope $J|\mathbf{q}|/\sqrt{2}$')
ax.set(xlabel=r'Inverse supercell size $1/L$',ylabel=r'Spectral energy window $\Omega_{50}/J$',title='Finite-size high-temperature spectral concentration, not a photon pole')
ax.legend(fontsize=8)
ax.grid(alpha=.2)
fig.tight_layout()
fig.savefig(R/'figures'/'infiniteT_R24_window.png',dpi=195)
plt.close(fig)
print('PASS QSI-24 two analytic bound figures')
