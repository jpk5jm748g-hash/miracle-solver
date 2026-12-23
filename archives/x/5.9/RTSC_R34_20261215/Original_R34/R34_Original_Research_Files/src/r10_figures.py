#!/usr/bin/env python3
"""R10 manuscript figures from preserved numerical data, no inferred material properties."""
from pathlib import Path
import json,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
B=Path(__file__).resolve().parent.parent;R=B/'results';F=B/'figures'
a=json.loads((R/'r10_tail_bounds.json').read_text())['rows']
a=[q for q in a if q['N']==24]
fig,ax=plt.subplots(figsize=(7,4.1))
ax.plot([v['M'] for v in a],[v['finite_Ritz_max'] for v in a],marker='o',label='Ritz leading eigenvalue')
ax.axhline(1,ls='--',label='linearized onset threshold')
ax.set_xlabel('Positive Matsubara frequencies M');ax.set_ylabel('Leading eigenvalue')
ax.set_ylim(.88,1.015);ax.grid(alpha=.2);ax.legend(fontsize=9)
fig.tight_layout();fig.savefig(F/'r10_matsubara_spectral.pdf');fig.savefig(F/'r10_matsubara_spectral.png',dpi=150);plt.close(fig)
fig,ax=plt.subplots(figsize=(7,4.2))
ax.plot([v['M'] for v in a],[v['tail_upper_using_S_schur'] for v in a],marker='o',label='Infinite tail norm upper bound')
ax.plot([v['M'] for v in a],[v['cross_upper_using_S_schur'] for v in a],marker='s',label='Cross block norm upper bound')
ax.set_xlabel('Retained positive Matsubara frequencies M');ax.set_ylabel('Certified formula, evaluated numerically')
ax.grid(alpha=.2);ax.legend(fontsize=9);fig.tight_layout()
fig.savefig(F/'r10_tail_bounds.pdf');fig.savefig(F/'r10_tail_bounds.png',dpi=150);plt.close(fig)
b=json.loads((R/'r10_meissner_bcs.json').read_text());fig,ax=plt.subplots(figsize=(7,4.2))
for i,name in enumerate(['x (fourth-neighbor hopping)','y','z']):
 ax.plot([r['grid_N'] for r in b],[r['stiffness_coefficients_eV'][i] for r in b],marker='o',label=name)
ax.set_xlabel('Independent Brillouin-angle grid N per axis');ax.set_ylabel('Gauge-covariant BCS twist coefficient (eV)')
ax.grid(alpha=.2);ax.legend(fontsize=9);fig.tight_layout()
fig.savefig(F/'r10_bcs_stiffness.pdf');fig.savefig(F/'r10_bcs_stiffness.png',dpi=150);plt.close(fig)
c=json.loads((R/'r10_coulomb_sweep.json').read_text())['rows'];fig,ax=plt.subplots(figsize=(7,4.2))
for N in [24,32]:
 vals=[p for p in c if p['N']==N]
 ax.plot([p['mu_star'] for p in vals],[p['eigenvalue'] for p in vals],marker='o',label=f'{N}^3 electronic grid')
ax.axhline(1,ls='--');ax.set_xlabel('Prescribed Coulomb pseudopotential')
ax.set_ylabel('Largest screened six-frequency even-sector eigenvalue');ax.legend(fontsize=9);ax.grid(alpha=.2)
fig.tight_layout();fig.savefig(F/'r10_coulomb_sensitivity.pdf');fig.savefig(F/'r10_coulomb_sensitivity.png',dpi=150);plt.close(fig)
print('R10_PLOTS',4)
