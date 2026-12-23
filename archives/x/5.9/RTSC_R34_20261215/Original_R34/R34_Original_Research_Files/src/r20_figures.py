#!/usr/bin/env python3
"""Scientific plots generated only from R20 reproducible JSON."""
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
B=Path(__file__).resolve().parent.parent
r=json.loads((B/'results/r20_exact_manybody.json').read_text())
g=r['gaussian']; es=r['exact_diagonalization']
fig,ax=plt.subplots(figsize=(7.2,3.8))
ax.semilogy([v['nb'] for v in es],[v['absolute_identity_residual'] for v in es],marker='o')
ax.axhline(1e-10,ls='--',lw=1)
ax.set(xlabel='Bosonic oscillator states (ED cutoff)',ylabel='Absolute propagator-identity residual',title='R20: exact interacting phonon-density identity')
ax.grid(alpha=.25)
fig.tight_layout();fig.savefig(B/'figures/r20_exact_propagator.pdf');fig.savefig(B/'figures/r20_exact_propagator.png',dpi=175);plt.close(fig)
fig,ax=plt.subplots(figsize=(8.1,3.9))
raw=float(g['bare_no_gap_Lambda']);s0=float(g['universal_static_gap_norm_coefficient_per_variance']);sd=float(g['universal_dynamic_gap_norm_coefficient_per_variance']);sd_fs=float(g['dynamic_gap_norm_upper']);v=float(g['variance_cap_at_1p28'])
labels=['One channel:\nany filling','One channel:\nfilling 1.28','One channel:\nf-sum','Two channels:\nf-sum']
values=[(raw,s0,sd),(raw,s0*v,sd*v),(raw,s0*v,sd_fs),(raw,2*s0,2*sd_fs)]
x=np.arange(4)
ax.bar(x,[u[0] for u in values],label='Bare phonon')
ax.bar(x,[u[1] for u in values],bottom=[u[0] for u in values],label='Static full density response')
ax.bar(x,[u[2] for u in values],bottom=[u[0]+u[1] for u in values],label='Nonzero-frequency full response')
ax.axhline(1,ls='--',lw=1,label='Nonzero-gap necessary threshold')
ax.set_xticks(x,labels)
ax.set(ylabel='Certified sufficient no-gap norm upper bound',title='R20: all-state full-density-response certificate',ylim=(0,1.08))
ax.legend(loc='upper right',fontsize=8);ax.grid(axis='y',alpha=.25)
fig.tight_layout();fig.savefig(B/'figures/r20_no_gap_enclosure.pdf');fig.savefig(B/'figures/r20_no_gap_enclosure.png',dpi=175);plt.close(fig)
print('R20 figures DONE')
