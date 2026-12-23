#!/usr/bin/env python3
"""Generate numerical finite-size plot (not a thermodynamic proof)."""
from pathlib import Path
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0,str(Path(__file__).parent))
from verify_extension_v12 import exact_counts
from verify_extension_v13 import curve, WH

ROOT=Path(__file__).resolve().parent.parent
fig,ax=plt.subplots(figsize=(6.5,3.5))
rs=np.geomspace(1e-5,1,32)
for L in (2,3,4):
    counts=exact_counts(L)
    vs=[]
    for rho in rs:
        g=curve(counts,1.0,float(rho))
        mean=float(np.dot(WH,g))
        vs.append(float(np.dot(WH,(g-mean)**2)))
    ax.plot(rs,vs,label=f'$L={L}$')
ax.set_xscale('log');ax.set_ylim(bottom=0)
ax.set_xlabel(r'Shared Gaussian variance fraction $\rho$')
ax.set_ylabel(r'$\mathrm{Cov}(Y_1,Y_2)$')
ax.legend(frameon=False);ax.grid(alpha=0.22)
fig.tight_layout()
fig.savefig(ROOT/'figures'/'v13_common_mode_covariance.pdf',bbox_inches='tight')
fig.savefig(ROOT/'figures'/'v13_common_mode_covariance.png',dpi=160,bbox_inches='tight')
print('V13 numerical figure saved')
