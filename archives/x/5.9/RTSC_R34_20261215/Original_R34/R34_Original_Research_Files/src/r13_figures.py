#!/usr/bin/env python3
"""R13 reproducible figures, numerical diagnostics rather than material tests."""
from pathlib import Path
import numpy as np,json
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent.parent;P=ROOT/'figures';P.mkdir(exist_ok=True)
h=json.loads((ROOT/'results/r13_screened_coulomb_harmonics.json').read_text())['rows']
k=np.array([x['kappa'] for x in h]);m1=np.array([x['mu_star_first_harmonic'] for x in h]);m2=np.array([x['mu_star_110'] for x in h]);m3=np.array([x['mu_star_200'] for x in h]);
fig,ax=plt.subplots(figsize=(7.2,3.7));ax.plot(k,m1,'o-',label=r'$\mu^*_{(1,0,0)}$');ax.plot(k,m2,'s-',label=r'$\mu^*_{(1,1,0)}$');ax.plot(k,m3,'^-',label=r'$\mu^*_{(2,0,0)}$');ax.axhline(.12,ls=':',label=r'uniform $\mu^*_0=0.12$');ax.set(xlabel=r'lattice screening parameter $\kappa$',ylabel='Fourier Coulomb repulsion',xscale='log');ax.legend(fontsize=8);ax.grid(alpha=.25);fig.tight_layout();fig.savefig(P/'r13_yukawa_harmonics.pdf');fig.savefig(P/'r13_yukawa_harmonics.png',dpi=180);plt.close(fig)
r=json.loads((ROOT/'results/r13_yukawa_eigen.json').read_text())['rows'];ns=sorted(set(x['N'] for x in r if x['sector']=='even'))
fig,ax=plt.subplots(figsize=(7.2,3.7))
for kind,kap,label,marker in [('contact',None,'contact rank-one','o'),('yukawa',1.,r'lattice Yukawa $\kappa=1$','s'),('yukawa',4.,r'lattice Yukawa $\kappa=4$','^')]:
 vals=[]
 for n in ns:
  matches=[x['eigenvalue'] for x in r if x['N']==n and x['sector']=='even' and x['kind']==kind and (kap is None or x['kappa']==kap)]
  vals.append(matches[0] if matches else float('nan'))
 ax.plot(ns,vals,marker+'-',label=label)
ax.axhline(1.,ls='--',label='linear pairing threshold');ax.set(xlabel=r'electronic transformed grid $N^3$',ylabel=r'largest $M=6$ screened pairing eigenvalue',xticks=ns);ax.legend(fontsize=8);ax.grid(alpha=.25);fig.tight_layout();fig.savefig(P/'r13_coulomb_grid_comparison.pdf');fig.savefig(P/'r13_coulomb_grid_comparison.png',dpi=180);plt.close(fig)
tr=json.loads((ROOT/'results/r13_nonlinear_fixedZ.json').read_text())[0]['trace'];fig,ax=plt.subplots(figsize=(7.2,3.5));ax.plot([x['iteration'] for x in tr],[x['max_gap_meV'] for x in tr],'o-');ax.set(xlabel='nonlinear fixed-point iteration',ylabel='maximum gap (meV)',xscale='log');ax.grid(alpha=.25);fig.tight_layout();fig.savefig(P/'r13_nonlinear_gap_convergence.pdf');fig.savefig(P/'r13_nonlinear_gap_convergence.png',dpi=180);plt.close(fig)
print('Generated 3 figures')
