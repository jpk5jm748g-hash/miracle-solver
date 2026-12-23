#!/usr/bin/env python3
"""Plots from R25 executed calculations; no synthetic simulation points."""
from pathlib import Path
import json, math
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent.parent
z=json.loads((ROOT/'results/r25_gibbs_certificate.json').read_text())
y=json.loads((ROOT/'results/r25_dimer_gibbs.json').read_text())
R=z['thermal_Chernoff_and_free_energy_records']
xx=[r['m'] for r in R]; yy=[r['log_prob_upper']/math.log(10) for r in R]
fig,ax=plt.subplots(figsize=(7,3.8));ax.plot(xx,yy,'o-',lw=1.7,markersize=4)
ax.axhline(0,linestyle='--',linewidth=.8);ax.set_xlabel('Total-boson cutoff threshold m');ax.set_ylabel('log10 upper bound on exact 300 K Gibbs tail')
ax.set_title('R25: analytic, full-Fock thermal tail certificate');ax.grid(alpha=.25)
fig.tight_layout();fig.savefig(ROOT/'figures/r25_thermal_cutoffs.pdf');plt.close(fig)
R=y['results'];xx=[r['m_total_phonon_less_than'] for r in R]
fig,ax=plt.subplots(figsize=(7,3.8)); ax.plot(xx,[r['free_energy_300K_eV_low_spectrum'] for r in R],'o-',label='Gibbs(PHP) free energy (eV)')
ax.set_xlabel('Two-site total boson threshold m');ax.set_ylabel('Free energy (eV)')
ax2=ax.twinx();ax2.plot(xx,[r['pair_lambda_max_300K_low_spectrum'] for r in R],'s--',label='largest pair eigenvalue')
ax2.set_ylabel('Pair-matrix leading eigenvalue')
ax.grid(alpha=.25);ax.set_title('R25: computed 300 K quantum-phonon thermal states')
fig.tight_layout();fig.savefig(ROOT/'figures/r25_dimer_gibbs.pdf');plt.close(fig)
print('R25_FIGURES_PASS')
