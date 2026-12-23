#!/usr/bin/env python3
"""Reproduce additional V2 vector figures from stored exact coefficients/quadrature."""
import csv, json, math
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
DATA=ROOT/'data'; FIG=ROOT/'figures';FIG.mkdir(exist_ok=True)
obj=json.loads((DATA/'extension_v2_results.json').read_text())
p=np.linspace(0,1,301)
fig,ax=plt.subplots(figsize=(6.4,3.45))
for record in obj['crossing_Russo']:
    n=record['n']; C=record['counts_by_occupied_sites']
    b=sum(c*(1-p)**k *p**(n-k) for k,c in enumerate(C))
    ax.plot(p,b,label=f"{record['side']} x {record['side']} (exact polynomial)",lw=1.6)
ax.scatter([0.5],[0.5],marker='o',s=18,color='black',zorder=9)
ax.axvline(.5,color='0.7',linewidth=.8,linestyle='--')
ax.set(xlim=(0,1),ylim=(0,1.02),xlabel='Measurement probability p',ylabel='Boundary-to-boundary Bell success')
ax.legend(frameon=False,fontsize=8)
fig.tight_layout();fig.savefig(FIG/'russo_crossing_exact.pdf');plt.close(fig)
rows=list(csv.DictReader((DATA/'two_replica_gaussian.csv').open()))
s=np.array([float(x['sigma']) for x in rows]);v=np.array([float(x['Var_environment_conditional_B']) for x in rows]);m=np.array([float(x['annealed_B']) for x in rows]);
fig,ax=plt.subplots(figsize=(6.4,3.4))
ax.plot(s,v,'o-',label=r'$\mathrm{Var}_G\, Q_G(A)$')
ax.set(xlabel=r'Gaussian strength standard deviation $\sigma$',ylabel='Quenched conditional-success variance',xlim=(0,4.1),ylim=(0,.115))
ax.legend(frameon=False,fontsize=9)
fig.tight_layout();fig.savefig(FIG/'gaussian_quenched_replica.pdf');plt.close(fig)
print('Created 2 vector PDF figures')
