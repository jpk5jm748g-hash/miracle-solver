#!/usr/bin/env python3
"""Deterministic R18 vector and raster research figures."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent.parent
D=json.loads((ROOT/'results/r18_retarded_bound.json').read_text())
F=ROOT/'figures';F.mkdir(exist_ok=True)
rows=D['gaussian_width_sweep']; base=D['base']
plt.rcParams.update({'font.size':9,'axes.grid':True,'grid.alpha':.2,'figure.dpi':130})
fig,ax=plt.subplots(figsize=(7.2,4.3))
x=[r['sigma_cells'] for r in rows]
y=[r['universal_Tc_bound_K'] for r in rows]
ax.plot(x,y,'o-',linewidth=2,label='All-Matsubara necessary bound for the bare-phonon reduction')
ax.axhline(300,linestyle='--',label='Target 300 K')
ax.scatter([.85],[base['universal_Tc_upper_K']],marker='D',s=54,label='R17 Gaussian 0.85')
ax.set(xlabel='Real-space Gaussian width (lattice cells)',ylabel='Upper bound on reduced-model pairing temperature (K)',title='R18 — Gaussian reshaping alone cannot reach 300 K at the original coupling')
ax.set_ylim(0,330);ax.legend(fontsize=7)
fig.tight_layout();fig.savefig(F/'r18_gaussian_bound.pdf');fig.savefig(F/'r18_gaussian_bound.png');plt.close(fig)
fig,ax=plt.subplots(figsize=(7.2,4.4))
x=[r['sigma_cells'] for r in rows]
y=[r['g_min_300K_eV'] for r in rows]
ax.plot(x,y,'o-',linewidth=2,label='Necessary coupling for 300 K at fixed bare phonon')
ax.axhline(.055,linestyle='--',label='R15/R17 coupling g=0.055 eV')
ax.axhline(base['g_min_300K_eV'],linestyle=':',label='Threshold at original width sigma=0.85')
ax.scatter([.85],[base['g_min_300K_eV']],marker='D',s=45)
ax.set(xlabel='Real-space Gaussian width (lattice cells)',ylabel='Required coupling lower bound g (eV)',title='R18 — 300 K necessary coupling as a function of Gaussian width')
ax.legend(fontsize=7)
fig.tight_layout();fig.savefig(F/'r18_coupling_threshold.pdf');fig.savefig(F/'r18_coupling_threshold.png');plt.close(fig)
fig,ax=plt.subplots(figsize=(7.2,4.3))
num=D['finite_grid_even_frequency_fft']
x=[r['N'] for r in num]
y=[r['leading_eigenvalue'] for r in num]
ax.plot(x,y,'o-',linewidth=2,label='Numerical maximum, with M increasing with grid size')
ax.axhline(base['universal_300K_eigenvalue_upper'],linestyle=':',label='Certified analytic bound over all Matsubara frequencies')
ax.axhline(1,linestyle='--',label='Pairing threshold = 1')
ax.set(xlabel='Electronic-momentum grid points per axis',ylabel='Linearized pairing eigenvalue at 300 K',title='R18 — 3D FFT retarded pairing calculation with R15 band')
ax.set_ylim(0,.024)
ax.legend(fontsize=7)
fig.tight_layout();fig.savefig(F/'r18_fft_spectrum.pdf');fig.savefig(F/'r18_fft_spectrum.png');plt.close(fig)
fig,ax=plt.subplots(figsize=(7.2,4.0))
rows=D['fixed_grid_N16_frequency_convergence'];x=[r['M'] for r in rows]; y=[r['leading_eigenvalue'] for r in rows]
ax.plot(x,y,'o-',linewidth=1.8)
ax.set(xlabel='Number of positive Matsubara frequencies (N=16 cubic grid)',ylabel='Largest eigenvalue at 300 K',title='R18 — Frequency-cutoff convergence of screened-free Gaussian phonon kernel')
ax.ticklabel_format(axis='y',style='plain',useOffset=False)
fig.tight_layout();fig.savefig(F/'r18_frequency_convergence.pdf');fig.savefig(F/'r18_frequency_convergence.png');plt.close(fig)
print('R18 figures: 4 PDF and 4 PNG created.')
