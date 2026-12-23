#!/usr/bin/env python3
"""Reproducible vector graphics for V3; numerical quadrature clearly marked."""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent.parent
OUT=ROOT/'figures';OUT.mkdir(exist_ok=True)
d=json.load((ROOT/'data/v3_certificates.json').open())

fig,ax=plt.subplots(figsize=(6.2,3.5))
rows=d['gaussian_variance_samples']
for L in [2,3,4]:
    sub=[r for r in rows if r['L']==L]
    ax.plot([r['sigma'] for r in sub],[r['environment_variance_quadrature'] for r in sub],
            '-o',ms=3.5,lw=1.3,label=f'{L} x {L} site patch')
ax.axhline(0.25,ls='--',lw=0.9,color='gray',label='Frozen, zero-monitoring-noise limit')
ax.set(xlabel='Gaussian strength spread $\\sigma$',ylabel='Variance of conditional Bell success',
       ylim=(-0.006,0.26),xlim=(0,12))
ax.legend(loc='upper left',fontsize=7.5,frameon=False)
fig.tight_layout();fig.savefig(OUT/'gaussian_env_variance_v3.pdf');plt.close(fig)

fig,ax=plt.subplots(figsize=(6.3,3.35))
for item in d['independent_integer_certificates']:
    L=item['L'];N=item['n_sites'];
    den=item['variance_spectral_denominator']
    ks=np.arange(1,N+1)
    mass=np.array([item['variance_spectral_weights_numerator_by_degree'][str(k)]/den/.25 for k in ks])
    ax.plot(ks,mass,marker='.',ms=5,lw=1.25,label=f'{L} x {L}')
ax.set(xlabel='Fourier degree $|S|$',ylabel='Fraction of nonconstant spectral mass',
       xlim=(1,16),ylim=(-0.02,0.71))
ax.legend(fontsize=8,frameon=False)
fig.tight_layout();fig.savefig(OUT/'fourier_spectral_mass_v3.pdf');plt.close(fig)

fig,ax=plt.subplots(figsize=(6.2,3.4))
T=np.geomspace(1,1000,120)
for L in (2,3,4):
    v=next(r['environment_variance_quadrature'] for r in rows if r['sigma']==1 and r['L']==L)
    ax.plot(T,.25/T+(1-1/T)*v,lw=1.2,label=f'Static Gaussian, {L} x {L}')
ax.plot(T,.25/T,ls='--',lw=1.6,color='black',label='Refreshed Gaussian, any size')
ax.set_xscale('log');ax.set_yscale('log')
ax.set(xlabel='Independent circuit cycles $T$',ylabel='Variance of Bell success frequency')
ax.legend(fontsize=7.2,frameon=False)
fig.tight_layout();fig.savefig(OUT/'temporal_variance_v3.pdf');plt.close(fig)
print('V3 figures:',', '.join(x.name for x in sorted(OUT.glob('*v3.pdf'))))
