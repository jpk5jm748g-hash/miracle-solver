#!/usr/bin/env python3
"""Plot only exact analytically derived initial energy-density derivatives."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]
g=0.41
rates=np.linspace(0,0.4,201)
fig,ax=plt.subplots(figsize=(6.7,3.6))
ax.plot(rates,-2*g*rates,label='Logical-gauge jumps: exact leakage')
ax.plot(rates,np.zeros_like(rates),label='Gauge-only jumps: exact protection',linestyle='--')
ax.scatter([0.19],[-2*0.19*g],marker='o',label='6-qubit audit point')
ax.set_xlabel('Balanced Lindblad rate $\\gamma$')
ax.set_ylabel(r'Initial reference-energy-density slope')
ax.set_title('Unital, non-Hermitian channel: exact energy response')
ax.grid(alpha=0.23)
ax.legend(fontsize=8,loc='lower left')
fig.tight_layout()
fig.savefig(ROOT/'figures'/'r7_unital_leakage.png',dpi=190)
plt.close(fig)
print('Wrote figures/r7_unital_leakage.png')
