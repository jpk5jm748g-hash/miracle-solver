#!/usr/bin/env python3
"""Deterministic evaluation of the exact V10 scalar covariance kernel."""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path

def kernel_scaled(T, h):
    # dimensionless time decay h=a/T; T>=2, h>0; no subtraction near zero used
    q=np.exp(-h)
    a=T*h
    S=1/T+2/T**2*sum((T-k)*q**k for k in range(1,T))
    I=2*(a-1+np.exp(-a))/a**2
    M=sum((2-np.exp(-h*j)-np.exp(-h*(T-j)))/a for j in range(1,T+1))/T
    return T*(S+I-2*M)

h=np.geomspace(.025,25,280)
fig,ax=plt.subplots(figsize=(7.0,4.4))
for T in (2,4,8,16):
    ax.plot(h,[kernel_scaled(T,z) for z in h],label=f'T = {T}')
ax.axhline(1,linestyle='--',linewidth=1.3,label='Proven bound $T K_T(a)\\leq 1$')
ax.set_xscale('log')
ax.set_ylim(-.03,1.07)
ax.set_xlabel('Dimensionless spectral rate $a/T$')
ax.set_ylabel('$T K_T(a)$')
ax.set_title('Exact reversible-memory sampling error')
ax.legend(loc='lower right',frameon=False)
ax.grid(alpha=.2)
fig.tight_layout()
path=Path(__file__).resolve().parents[1]/'figures'
path.mkdir(exist_ok=True)
fig.savefig(path/'v10_reversible_kernel.pdf')
fig.savefig(path/'v10_reversible_kernel.png',dpi=180)
print(path/'v10_reversible_kernel.pdf')
