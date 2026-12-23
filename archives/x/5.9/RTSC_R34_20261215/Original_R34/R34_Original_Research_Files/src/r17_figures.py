#!/usr/bin/env python3
"""Reproduce R17 three quantitative research figures from saved computations."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent.parent
R=json.loads((ROOT/'results/r17_thermodynamic.json').read_text())
FIG=ROOT/'figures';FIG.mkdir(exist_ok=True)
def export(fig,name):
    fig.savefig(FIG/f'{name}.pdf',bbox_inches='tight')
    fig.savefig(FIG/f'{name}.png',bbox_inches='tight',dpi=210)
    plt.close(fig)

g=R['global_mode_coherent_trial']
L=np.array([v['L'] for v in g]); V=L**3
fig,ax=plt.subplots(figsize=(7.3,4.25))
ax.plot(V,[v['fixed_g_trial_E_per_cell_eV'] for v in g],'-o',label='Fixed collective phonon coupling g')
ax.plot(V,[v['kac_scaled_trial_E_per_cell_eV'] for v in g],'-s',label=r'Kac-scaled coupling $g/\sqrt{V}$')
ax.axhline(0,linestyle=':',linewidth=0.8)
ax.set_xlabel('3D unit-cell volume $V=L^3$')
ax.set_ylabel('Variational trial energy per cell (eV)')
ax.set_title('R17: fixed global oscillator coupling is thermodynamically unstable')
ax.legend(loc='lower left',fontsize=9)
ax.grid(alpha=.2)
export(fig,'r17_collective_scaling')

fw=R['literal_fixed_width_global_mode']
fig,ax=plt.subplots(figsize=(7.3,4.1))
ax.plot([v['L'] for v in fw],[-v['phonon_energy_shift_per_cell_eV'] for v in fw],'-o',
        label='Magnitude of exact coherent phonon energy density')
ax.plot([v['L'] for v in fw],[(R['parameters']['g_eV']**2/R['parameters']['omega_eV'])*fw[-1]['one_direction_gaussian_norm']**4/v['L'] for v in fw],
        '--',label='Asymptotic 1/L profile')
ax.set_xlabel('L for cubic V = L^3 cells')
ax.set_ylabel('Phonon trial energy magnitude per cell (eV)')
ax.set_title('R17: a literal fixed-width global phonon is subextensive')
ax.grid(alpha=.2);ax.legend(fontsize=8)
export(fig,'r17_fixed_width_dilution')

loc=R['local_phonon_normalized_gaussian']; z=np.array([v['L'] for v in loc]);
fig,ax=plt.subplots(figsize=(7.3,4.3))
ax.plot(z,[v['residual_onsite_pair_repulsion_eV'] for v in loc],'-o',label='Residual bare onsite repulsion')
ax.plot(z,[v['induced_static_onsite_pair_attraction_eV'] for v in loc],'-s',label='Magnitude of phonon-induced attraction')
ax.axhline(R['parameters']['bare_local_U_eV'],linestyle='--',linewidth=1,label='Bare opposite-spin onsite repulsion')
ax.set_xlabel('Periodic lattice length L (Gaussian width = 0.85 cell)')
ax.set_ylabel('Static onsite interaction energy (eV)')
ax.set_title('R17: finite-range Gaussian phonons leave onsite repulsion positive')
ax.set_ylim(bottom=0)
ax.grid(alpha=.2);ax.legend(fontsize=8)
export(fig,'r17_local_gaussian_pair')

n=R['free_threeband_normal_diagnostic']; ns=np.array([v['N'] for v in n]);
fig,ax=plt.subplots(figsize=(7.3,4.3))
ax.plot(ns,[v['optical_D_y_eV'] for v in n],'-o',label='Finite-temperature optical Drude y')
ax.plot(ns,[v['free_onsite_pair_eigen_max'] for v in n],'-s',label='Max onsite pair-correlation eigenvalue')
ax.axhline(0,linestyle='--',linewidth=1,label='Static normal-state transverse Meissner K = 0')
ax.set_xlabel('Quadrature points per transformed momentum axis')
ax.set_ylabel('Band-curvature coefficient (eV) or pair eigenvalue')
ax.set_title('R17: a ballistic normal metal is not a Meissner superconductor')
ax.grid(alpha=.2);ax.legend(fontsize=8)
export(fig,'r17_drude_pair_counterexample')
print('Generated four R17 figures in vector PDF and 210-dpi PNG.')
