#!/usr/bin/env python3
"""Exact analytic QSI-25 fourth moment and two moment-tail envelopes, not a photon spectrum."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
folder=Path(__file__).resolve().parent/'figures';folder.mkdir(exist_ok=True)
# Dimensionless demonstration values, NOT measured parameters
U=1.0; J=0.16
L=np.arange(2,65)
z=np.sin(np.pi/(2*L))**2
m2=3*J**2*z
m4=(4.5*U**2*J**2+24*J**4)*z+72*J**4*z**2
ratio=m4/m2
limit=1.5*U**2+8*J**2
fig,ax=plt.subplots(figsize=(6.7,4.1))
ax.plot(L,ratio,label=r'Exact $\mu_4/\mu_2$')
ax.axhline(limit,linestyle='--',label=r'Exact $L\to\infty$ limit')
ax.set(xlabel=r'Periodic primitive size $L$',ylabel=r'$\mu_4/\mu_2$ (energy squared)',title='QSI-25: exact infinite-temperature current-weighted scale')
ax.legend();ax.grid(alpha=0.25);fig.tight_layout();fig.savefig(folder/'fourth_R25_ratio.png',dpi=190);plt.close(fig)
L0=6;z0=np.sin(np.pi/(2*L0))**2
m20=3*J**2*z0;m40=(4.5*U**2*J**2+24*J**4)*z0+72*J**4*z0**2
O=np.linspace(.12,3,450)
tail=np.minimum(.25,np.minimum(m20/O**2,m40/O**4))
fig,ax=plt.subplots(figsize=(6.7,4.1))
ax.plot(O,m20/O**2,label=r'$\mu_2/\Omega^2$')
ax.plot(O,m40/O**4,label=r'$\mu_4/\Omega^4$')
ax.plot(O,tail,linestyle='--',label='Certified combined upper bound')
ax.set(xlabel=r'Threshold $\Omega$ (energy)',ylabel='Upper bound on total two-sided spectral weight',title='QSI-25: high-energy tail bound, not a measured spectrum',ylim=(0,.27))
ax.grid(alpha=.25);ax.legend();fig.tight_layout();fig.savefig(folder/'fourth_R25_tail.png',dpi=190);plt.close(fig)
print('Created two exact-formula QSI-25 figures')
