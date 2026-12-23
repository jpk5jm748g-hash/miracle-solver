#!/usr/bin/env python3
"""R22 transparent plots of exact diagonalization + LF projection comparison."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
base=Path(__file__).resolve().parent.parent
A=json.load(open(base/'results'/'r22_exact_dimer.json'))['results']
B=json.load(open(base/'results'/'r22_canonical_300K_pair.json'))['data']
C=json.load(open(base/'results'/'r22_grandcanonical_300K.json'))['data']

# Choose maximum cutoff for each frequency
D={}
for x in A:
 om=x['Omega_eV']
 if om not in D or x['n_ph_states_per_site']>D[om]['n_ph_states_per_site']:D[om]=x
v=[D[x] for x in sorted(D)]
fig,ax=plt.subplots(figsize=(7.4,4.1))
ax.plot([x['Omega_eV'] for x in v],[x['exact_pair_binding_eV'] for x in v], 'o-',label='Full electron + explicit phonons (finite cutoff)')
ax.axhline(v[0]['projected_pair_binding_eV'],ls='--',label='LF vacuum-projected electronic model')
ax.set(xlabel='Optical phonon energy (eV)',ylabel='Ground-state two-electron binding (eV)',title='R22: retuned microscopic family with identical projected parameters')
ax.set_xscale('log');ax.grid(alpha=.25);ax.legend(fontsize=7)
fig.tight_layout();fig.savefig(base/'figures'/'r22_pair_binding_frequency.pdf');plt.close(fig)

fig,ax=plt.subplots(figsize=(7.4,4.1))
oms=np.array([x['Omega_eV'] for x in v]); diffs=np.array([x['binding_difference_eV'] for x in v])
ax.loglog(oms,diffs,'o-',label='Unprojected ED minus LF pair binding')
ax.loglog(oms,diffs[-1]*(oms[-1]/oms)**2,'--',label=r'Frequency$^{-2}$ reference, anchored at last point')
ax.set(xlabel='Optical phonon energy (eV)',ylabel='Absolute pair-binding deviation (eV)',title='R22: controlled finite-volume antiadiabatic limit')
ax.grid(alpha=.25,which='both');ax.legend(fontsize=8)
fig.tight_layout();fig.savefig(base/'figures'/'r22_antiadiabatic_rate.pdf');plt.close(fig)

fig,ax=plt.subplots(figsize=(7.4,4.1))
ax.plot([x['ncut'] for x in C],[x['exact_pair_max_eigen'] for x in C], 'o-',label='Explicit phonons, 300 K, density 1.28')
ax.axhline(C[-1]['projected_pair_max_eigen'],ls='--',label='LF vacuum projected')
ax.set(xlabel='Phonon states per site',ylabel='Largest finite-dimer pair density-matrix eigenvalue',title='R22: same target density, equal two-site Hamiltonian input')
ax.grid(alpha=.25);ax.legend(fontsize=8)
fig.tight_layout();fig.savefig(base/'figures'/'r22_grandcanonical_pairs.pdf');plt.close(fig)
print('R22 generated 3 figures')
