#!/usr/bin/env python3
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(__file__).resolve().parent.parent/'results';F=R.parent/'figures'
rows=[json.loads(line) for line in (R/'r11_grid_scan.jsonl').read_text().splitlines()]
labels={'full':'Unrestricted, $\\mu^*=0$','even':'Even, $\\mu^*=0.12$','odd-even':'Half-translation-odd, $\\mu^*=0$'}
fig,ax=plt.subplots(figsize=(7.2,4.5))
for sec,mu in [('full',0),('even',.12),('odd-even',0)]:
 items=sorted((r for r in rows if r['M']==6 and r['sector']==sec and r['mu_star']==mu),key=lambda x:x['N'])
 ax.plot([r['N'] for r in items],[r['eigenvalue'] for r in items],'-o',label=labels[sec])
ax.axhline(1,color='black',linestyle='--',linewidth=.9,label='pairing threshold')
ax.set_xlabel('Number of electron-grid points per reciprocal-lattice axis')
ax.set_ylabel('Largest screened finite-block pairing eigenvalue')
ax.set_title('R11 finite-grid screened pairing versus Coulomb channel')
ax.legend(fontsize=9);fig.tight_layout()
fig.savefig(F/'r11_screened_channel_scan.pdf')
fig.savefig(F/'r11_screened_channel_scan.png',dpi=160)
print('figures generated')
