#!/usr/bin/env python3
"""Plot V8 OU crossover from explicitly labelled quadrature data."""
from pathlib import Path
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent.parent
rows=list(csv.DictReader((ROOT/'data/v8_ou_crossover.csv').open()))
fig,ax=plt.subplots(figsize=(7.0,4.2))
for side in (2,3,4):
    rr=[r for r in rows if int(r['L'])==side]
    ax.plot([float(r['lambda']) for r in rr],
            [float(r['OU_integrated_success_variance_quadrature']) for r in rr],
            '-o',label=f'L={side} (sigma=1)')
ax.set_xscale('symlog',linthresh=0.1)
ax.set_xlabel(r'OU time-mixing parameter $\lambda$')
ax.set_ylabel(r'$\mathrm{Var}(A_\lambda)$')
ax.set_title('Exact OU variance formula; quadrature of finite Hermite series')
ax.grid(True,alpha=0.3)
ax.legend(frameon=False)
fig.tight_layout()
fig.savefig(ROOT/'figures/v8_ou_crossover.pdf')
fig.savefig(ROOT/'figures/v8_ou_crossover.png',dpi=170)
print('V8 figure written')
