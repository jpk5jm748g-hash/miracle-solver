#!/usr/bin/env python3
"""R2 figures; one independent plot per image, no manually assigned colors."""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]
r=json.loads((ROOT/'results'/'verification_r2.json').read_text())
figdir=ROOT/'figures'; figdir.mkdir(exist_ok=True)
# Formal O(T^3) per-cycle bound made dimensionless by T^3.
s=r['harmonic']['harmonic_scan']
w=np.array([row['omega'] for row in s])
y=np.array([row['energy_density_change']/row['period']**3 for row in s])
bound=np.array([row['one_cycle_upper_bound']/row['period']**3 for row in s])
fig,ax=plt.subplots(figsize=(7.2,4.1))
ax.plot(w,y,marker='o',label='Numerical $|\\Delta e_0(T)|/T^3$')
ax.plot(w,bound,marker='s',label='Uniform analytic upper bound / $T^3$')
ax.set_xscale('log',base=2); ax.set_yscale('log')
ax.set_xlabel('Angular frequency $\\omega$ (units with $\\hbar=1$)')
ax.set_ylabel('$|\\Delta e_0(T)|/T^3$')
ax.set_title('Second-order harmonic stroboscopic drift')
ax.grid(True,which='both',alpha=.2)
ax.legend(frameon=False,loc='center right',fontsize=8)
fig.tight_layout()
fig.savefig(figdir/'harmonic_r2.png',dpi=200)
plt.close(fig)
# Confidence envelope of OU pathwise energy bound vs number of independent rungs
s=r['gaussian_ou']['concentration_envelopes_99pct']
L=np.array([q['rungs'] for q in s]); ub=np.array([q['energy_density_99pct_upper'] for q in s]);
mean=np.array([2*8.47*(q['mean_F']) for q in s])
fig,ax=plt.subplots(figsize=(7.2,4.1))
ax.plot(L,ub,marker='o',label='Proved 99% upper envelope')
ax.plot(L,mean,linestyle='--',label='Mean path-integral baseline')
ax.set_xscale('log',base=2)
ax.set_ylim(0,1.65)
ax.set_xlabel('Independent rungs $L$')
ax.set_ylabel('Reference energy-density drift envelope')
ax.set_title('Stationary Gaussian OU errors at time $t=1$')
ax.grid(True,alpha=.2)
ax.legend(frameon=False,fontsize=8)
fig.tight_layout()
fig.savefig(figdir/'ou_concentration_r2.png',dpi=200)
plt.close(fig)
print('wrote R2 figures')
