#!/usr/bin/env python3
"""Deterministic V6 plots; analytical formula with labelled quadrature."""
from __future__ import annotations
from math import comb
from pathlib import Path
import csv, json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

ROOT=Path(__file__).resolve().parent.parent
FIG=ROOT/'figures'; FIG.mkdir(exist_ok=True)
DATA=ROOT/'data'
cert=json.loads((DATA/'v6_certificates.json').read_text())
series=cert['numerical_Gaussian_quadrature']
fig,ax=plt.subplots(figsize=(6.5,3.75))
for item in series:
    T=np.array([x['T'] for x in item['finite_T_examples']],dtype=float)
    V=np.array([x['exact_formula_evaluated_numerically'] for x in item['finite_T_examples']])
    ax.plot(T,T*V,marker='o',ms=3.2,label=f"L={item['L']}, s={item['sigma']:g}, g={item['gamma']:g}")
    ax.axhline(item['long_run_variance_approx'],alpha=0.18,ls='--',lw=0.9)
ax.set_xlabel('Number of independently reset monitored cycles T')
ax.set_ylabel(r'$T\,\mathrm{Var}(A_T)$')
ax.set_xscale('log')
ax.grid(alpha=.18)
ax.legend(fontsize=7,loc='upper left')
fig.tight_layout()
fig.savefig(FIG/'v6_long_run_variance.pdf',bbox_inches='tight')
plt.close(fig)

fig,ax=plt.subplots(figsize=(6.5,3.4))
T=10
x=np.arange(T+1)
ind=np.array([comb(T,k)/2**T for k in x])
frozen=np.array([0.5 if k in [0,T] else 0.0 for k in x])
ax.plot(x,ind,marker='o',label=r'Independent cycles ($\gamma=0$)')
ax.plot(x,frozen,marker='s',label=r'Frozen strong environment ($\gamma=1,\,\sigma\to\infty$)')
ax.set_xticks(x)
ax.set_xlabel('Number of extracted Bell pairs in T=10 resets')
ax.set_ylabel('Exact count probability')
ax.grid(alpha=.18)
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(FIG/'v6_exact_endpoint_distribution.pdf',bbox_inches='tight')
plt.close(fig)
print('v6 plots rendered')
