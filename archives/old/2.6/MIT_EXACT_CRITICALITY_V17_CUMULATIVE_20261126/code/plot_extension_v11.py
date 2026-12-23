#!/usr/bin/env python3
"""A figure from the V11 finite-time exact two-state variance formula."""
import csv
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

root=Path(__file__).resolve().parents[1]
with open(root/'data/v11_memory_crossover.csv',newline='') as f: r=list(csv.DictReader(f))
Ts=[int(x['T']) for x in r]
fig,ax=plt.subplots(figsize=(6.5,3.65))
for kappa in [0.5,1.0,1.5]:
    vals=[float(x[f'var_kappa_{kappa}']) for x in r]
    ax.plot(Ts,vals,marker='o',markersize=3.6,label=r'$\kappa='+str(kappa)+'$')
ax.axhline(1/16,linestyle=':',linewidth=1,label=r'$V=1/16$ frozen limit')
ax.set_xscale('log',base=2);ax.set_yscale('log')
ax.set_xlabel('Number of measurement cycles $T$')
ax.set_ylabel(r'Exact $\mathrm{Var}(A_T)$')
ax.set_title('Exact reversible two-state monitoring: clock-memory crossover')
ax.grid(True,alpha=.2);ax.legend(fontsize=8);fig.tight_layout()
(root/'figures').mkdir(parents=True,exist_ok=True)
fig.savefig(root/'figures/v11_memory_three_regimes.pdf')
fig.savefig(root/'figures/v11_memory_three_regimes.png',dpi=160)
print('Saved V11 figure.')
