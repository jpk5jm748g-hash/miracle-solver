#!/usr/bin/env python3
from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
D=Path(__file__).resolve().parents[1]
d=json.loads((D/'results/r15_continuum_enclosure.json').read_text())
fig,ax=plt.subplots(figsize=(7.3,3.3))
for i,k in enumerate(['coarse','fine','refined']):
 r=d[k];lo,hi=r['intersection'];t=sum(r['trial_numeric_interval_0_N'])/2
 ax.plot([lo,hi],[i,i],lw=5,color='#156E78',solid_capstyle='round');ax.scatter([t],[i],c='#a53725',s=60,zorder=5,marker='D')
ax.axvline(0,color='0.5',lw=.8);ax.set_xlim(0,14.5);ax.set_ylim(-.55,2.55);ax.set_yticks(range(3),['256 × 8','2048 × 64','6144 × 96']);ax.invert_yaxis();ax.set_xlabel(r'Torque / $\tau_{\rm ref}$');ax.set_ylabel('Physical parameter cells A × B');ax.grid(axis='x',alpha=.2);ax.spines[['top','right']].set_visible(False);fig.tight_layout();fig.savefig(D/'figures/fig18_r15_continuum_intervals.pdf');plt.close(fig)
