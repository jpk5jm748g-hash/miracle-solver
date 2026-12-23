#!/usr/bin/env python3
"""Render exact Taylor coefficients from independent full-Fock verification."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

root=Path(__file__).resolve().parent.parent
x=json.loads((root/'results'/'weak_hopping_clusters.json').read_text())
a=np.asarray(x['inputs']['mobius_flux']['logZ_coefficients'])
b=np.asarray(x['inputs']['untwisted_flux']['logZ_coefficients'])
idx=np.array([2,3,4])
fig,(ax,ax2)=plt.subplots(1,2,figsize=(8.4,3.35),gridspec_kw={'width_ratios':[1.2,1]})
ax.axhline(0,color='gray',lw=.8)
ax.plot(idx,a[idx],marker='o',ls='-',lw=1.7,label=r'$q=-1,\ \theta=0.37$')
ax.plot(idx,b[idx],marker='s',ls='--',lw=1.7,label=r'$q=+1,\ \theta=-0.22$')
ax.axvline(3,ls=':',color='gray',lw=1)
ax.set_xticks(idx)
ax.set_xlabel(r'Hopping order $k$')
ax.set_ylabel(r'$[t^k]\log Z(t)$')
ax.set_title('Orders 2--4',fontsize=10)
ax.grid(axis='y',alpha=.2)
ax2.bar([-.25,.25],[a[3],b[3]],width=.38)
ax2.set_xticks([-.25,.25],[r'$q=-1$',r'$q=+1$'])
ax2.set_ylabel(r'$[t^3]\log Z(t)$')
ax2.set_title('First winding-sensitive order',fontsize=10)
ax2.axhline(0,color='gray',lw=.8)
ax2.grid(axis='y',alpha=.2)
fig.suptitle('Interacting 3-site ring | full-Fock topological expansion',fontsize=11,y=1.02)
fig.tight_layout()
fig.savefig(root/'figures'/'weak_hopping_topology.pdf',bbox_inches='tight')
fig.savefig(root/'figures'/'weak_hopping_topology.png',dpi=160,bbox_inches='tight')
plt.close(fig)
