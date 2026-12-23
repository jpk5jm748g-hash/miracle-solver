#!/usr/bin/env python3
"""R15 figure: exact proven analytic lower bounds only; no sampled spectra."""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
root=Path(__file__).resolve().parent.parent
s=np.linspace(0,0.05,501)
fig,ax=plt.subplots(figsize=(6.5,3.4))
ax.plot(s,0.4-2*s,label=r'Clean: $0.4-2s_\pi$',linewidth=2)
ax.plot(s,0.4-2*s-0.050203,label=r'Gaussian event: $0.4-2s_\pi-0.050203$',linewidth=2)
ax.set(xlabel=r'$s_\pi=3|\theta_x|+2d_{2\pi}(\theta_y,\pi)$',ylabel=r'Certified lower bound for $\Delta_3$',xlim=(0,0.05),ylim=(0.22,0.42))
ax.grid(alpha=.2);ax.legend(loc='lower left',fontsize=9)
fig.tight_layout()
output=root/'figures/Fig7_R15_pi_gap_bounds.pdf'
fig.savefig(output,bbox_inches='tight')
plt.close(fig)
print(output)
