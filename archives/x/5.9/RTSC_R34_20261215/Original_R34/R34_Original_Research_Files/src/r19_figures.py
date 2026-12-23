#!/usr/bin/env python3
"""R19 figures from computed RPA/Gor'kov spectra and interval certificate."""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent.parent
F=ROOT/'figures';F.mkdir(exist_ok=True)
R=ROOT/'results'
rows=[json.loads((R/f'r19_screening_N{n}_M{m}.json').read_text()) for n,m in ((12,4),(16,6),(20,6))]

n=[v['electrons']['N'] for v in rows]
a=np.array([v['pairing_eigenvalues']['undressed']['largest_ritz'] for v in rows]);b=np.array([v['pairing_eigenvalues']['normal_RPA_screened']['largest_ritz'] for v in rows])
fig,ax=plt.subplots(figsize=(6.5,3.4))
ax.plot(n,a,'o-',label='Bare Gaussian optical phonon')
ax.plot(n,b,'s-',label='Normal-RPA dressed phonon')
ax.axhline(1,color='#555',linestyle=':',label='Pairing instability threshold = 1')
ax.axhline(.195699025,color='#444',linestyle='--',label='Certified continuum screened upper < 0.196')
ax.set_yscale('log');ax.set_ylim(.005,2)
ax.set_xlabel('Momentum grid N (N cubed)');ax.set_ylabel('Largest 300 K pairing eigenvalue')
ax.set_xticks(n);ax.grid(alpha=.19,which='both');ax.legend(fontsize=7,loc='upper right')
fig.tight_layout()
for ext in ('png','pdf'):
 fig.savefig(F/f'r19_pairing_comparison.{ext}',dpi=180)
plt.close(fig)

r=rows[1]
labels=['Sampled max static chi','Analytic bound, nominal mu', 'Continuum bound at filling 0.64', 'Necessary chi for nonzero gap']
values=[r['polarizability']['discrete_max_static_chi_eV_inv'],r['theorem']['chi_bound_eV_inv'],16.69744333050096, r['theorem']['chi_criterion_eV_inv']]
fig,ax=plt.subplots(figsize=(6.9,3.3))
y=np.arange(4)
ax.barh(y,values,color=['#8da6bf','#b8bbbd','#6a8eac','#bc8b7e'],height=.58)
for j,v in enumerate(values):ax.text(v+.14,j, f'{v:.3f}',va='center',fontsize=8)
ax.set_yticks(y,labels=labels,fontsize=8);ax.invert_yaxis()
ax.set_xlim(0,20.5);ax.set_xlabel('Density susceptibility (1/eV)')
ax.grid(alpha=.15,axis='x');ax.set_axisbelow(True)
fig.tight_layout()
for ext in ('png','pdf'):fig.savefig(F/f'r19_screening_envelopes.{ext}',dpi=180)
plt.close(fig)
print('R19 figures generated: pairing comparison, polarization enclosures')
