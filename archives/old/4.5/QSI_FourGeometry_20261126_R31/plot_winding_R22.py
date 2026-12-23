#!/usr/bin/env python3
"""Plot only the exact Dyson-tail finite-volume upper envelope.
Not a numerical XXZ time evolution or an infinite-volume prediction.
"""
from pathlib import Path
import numpy as np
from scipy.special import gammainc
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
x=np.linspace(0.01,2.5,280)
fig,ax=plt.subplots(figsize=(6.2,3.6))
for L in (2,3,4,6,8):
    # exp(x)*gammainc(L,x) = sum_{n=L}^infty x**n/n!, regularized lower gamma.
    tail=np.exp(x)*gammainc(L,x)
    ax.semilogy(x,np.minimum(1,tail**2),label=f'L={L}')
ax.set_xlim(0.01,2.5);ax.set_ylim(1e-13,1.3)
ax.set_xlabel(r'$x=\|V\|\,|t|/\hbar$ (finite-volume norm parameter)')
ax.set_ylabel(r'$\min\{1,R_L(x)^2\}$')
ax.set_title('Microscopic ice-winding transition: rigorous Dyson envelope')
ax.legend(ncol=3,fontsize=8)
ax.grid(True,which='both',alpha=.2)
fig.tight_layout()
p=ROOT/'figures'/'winding_R22.png'
fig.savefig(p,dpi=210)
print(f'Saved {p}')
