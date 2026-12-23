#!/usr/bin/env python3
"""Reproducible certified Dobrushin window plot; uses no data fitting."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
D=1.2484791065019694; U=1.6
beta=np.linspace(.06,.95,500)
r=beta*D/np.pi
alpha=beta**2*U**2/(16*(1-r)**2)*(6*r*r)/(1-6*r*r)
fig,ax=plt.subplots(figsize=(6.4,3.2))
ax.plot(beta,alpha,linewidth=1.9,label=r'Certified $A_*(\beta)$')
ax.axhline(1,ls='--',lw=1.1,label=r'Contraction threshold $A_*=1$')
ax.scatter([.65],[.0820441999180337],s=45,zorder=4)
ax.annotate(r'$\beta=0.65$\n$A_*=0.0820$',xy=(.65,.0820442),xytext=(.31,.52),arrowprops={'arrowstyle':'->'},fontsize=9)
ax.set_xlim(.05,.95);ax.set_ylim(0,2)
ax.set_xlabel(r'Inverse temperature $\beta$')
ax.set_ylabel(r'Dobrushin bound $A_*$')
ax.legend(loc='upper left',frameon=False,fontsize=8)
ax.grid(alpha=.2)
fig.tight_layout()
p=Path(__file__).resolve().parent.parent/'figures'/'falicov_dobrushin_window_20261122.pdf'
fig.savefig(p,bbox_inches='tight')
print(p)
