#!/usr/bin/env python3
"""Two vector figures showing exact finite-graph formula evaluation, not fits."""
import sys, math
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0,str(Path(__file__).resolve().parent))
from verify_extension_v4 import spectral_coefficients

ROOT=Path(__file__).resolve().parent.parent
FIG=ROOT/'figures';FIG.mkdir(exist_ok=True)

def weights(L):
    _,d,den=spectral_coefficients(L)
    return [(degree,num/den) for degree,num in d.items() if degree]

def cov(w,rho):
    return sum(ww*rho**j for j,ww in w)

def eta(r):
    return 2/np.pi * np.arcsin(r)

G=np.linspace(0,1,501)
fig,ax=plt.subplots(figsize=(6.5,3.8))
for L in [2,3,4]:
    W=weights(L)
    C=[cov(W,eta(g)) for g in G]
    ax.plot(G,C,label=f'$L={L}$')
ax.set(xlabel=r'Gaussian AR(1) memory $\gamma$',ylabel=r'$\mathrm{Cov}(Y_t,Y_{t+1})$',
       title=r'Exact sharp-strength ($\sigma\to\infty$) Bell autocovariance')
ax.set_xlim(0,1);ax.set_ylim(0,0.26);ax.grid(alpha=.2)
ax.legend(loc='upper left');fig.tight_layout()
fig.savefig(FIG/'v4_temporal_covariance.pdf')
plt.close(fig)

fig,ax=plt.subplots(figsize=(6.5,3.8))
T=20
for L in [2,3,4]:
    W=weights(L)
    ys=[]
    for g in G:
        value=1/(4*T)
        for k in range(1,T):
            value+=2/T**2*(T-k)*cov(W,eta(g**k))
        ys.append(value)
    ax.plot(G,ys,label=f'$L={L}$')
ax.axhline(1/(4*T),ls='--',lw=1,label='independent cycles')
ax.axhline(1/4,ls=':',lw=1,label='frozen limit')
ax.set(xlabel=r'Gaussian AR(1) memory $\gamma$',
       ylabel=r'$\mathrm{Var}(A_{20})$',
       title=r'Exact 20-cycle throughput variance ($\sigma\to\infty$)')
ax.set_xlim(0,1);ax.set_ylim(0,0.26);ax.grid(alpha=.2)
ax.legend(loc='upper left');fig.tight_layout()
fig.savefig(FIG/'v4_throughput_variance.pdf')
plt.close(fig)
print('Wrote two V4 vector figures')
