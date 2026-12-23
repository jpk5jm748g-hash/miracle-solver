#!/usr/bin/env python3
"""Plot reduced screened eigenvalues at multiple Matsubara cutoffs."""
import json, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
P=Path(__file__).resolve().parent.parent
r=json.load(open(P/'results/r09_multifrequency_eigen.json'))
fig,ax=plt.subplots(figsize=(8.6,4.5))
for n in (24,32,48,64):
 a=sorted([v for v in r if v['N_theta']==n],key=lambda z:z['positive_matsubara_count'])
 ax.plot([z['positive_matsubara_count'] for z in a],[z['top_dressed_reduced_eigenvalue'] for z in a],marker='o',label=f'Band-angle grid N={n}')
ax.axhline(1,linestyle='--',label='Linear gap instability threshold')
ax.set(xlabel='Number of positive Matsubara frequencies retained',ylabel='Largest reduced screened pairing eigenvalue',title='R09: screened multi-frequency eigenvalue regression (finite grids)')
ax.set_ylim(.85,1.025);ax.grid(alpha=.18);ax.legend(fontsize=8,loc='lower right');fig.tight_layout();fig.savefig(P/'figures/r09_multifrequency_eigen.pdf');fig.savefig(P/'figures/r09_multifrequency_eigen.png',dpi=180)
