#!/usr/bin/env python3
"""Generate R3 manuscript figures from verify_r3.py machine-readable output."""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[1]
data=json.loads((ROOT/'results/verification_r3.json').read_text())
out=ROOT/'figures'
out.mkdir(exist_ok=True)

scan=data['frequency_scan']
frequencies=np.array([v['omega'] for v in scan],float)
obs=np.array([v['one_period_rate_abs'] for v in scan],float)
upper=np.array([v['cycles'][0]['volume_independent_upper']/v['T'] for v in scan],float)

fig,ax=plt.subplots(figsize=(6.5,3.5),layout='constrained')
ax.loglog(frequencies,obs,'o-',lw=1.7,markersize=5,label='6-qubit exact circuit')
ax.loglog(frequencies,upper,'s--',lw=1.5,markersize=4,label='R3 analytic rate upper bound')
ax.set(xlabel=r'Drive angular frequency $\omega$', ylabel=r'$|\Delta E_0(T)|/(LT)$',
       title='Palindromic swap echo: one-period drift rate')
ax.grid(True,which='both',alpha=0.25)
ax.legend(fontsize=8)
fig.savefig(out/'echo_r3.png',dpi=210)
plt.close(fig)

widths=data['finite_width']['one_cycle']
x=np.array([v['fraction_width'] for v in widths])
y=np.array([v['energy_density_change'] for v in widths])
ymax=np.array([v['certified_one_period_upper'] for v in widths])
fig,ax=plt.subplots(figsize=(6.5,3.5),layout='constrained')
ax.plot(x,y,'o-',lw=1.7,label='Direct laboratory Schrödinger evolution')
ax.set_xlabel(r'Relative pulse duration $\delta/T$')
ax.set_ylabel(r'$|\Delta E_0(T)|/L$ (numerical)')
ax.grid(True,alpha=0.25)
ax2=ax.twinx()
ax2.plot(x,ymax,'s--',linewidth=1.6,label='Analytic upper bound')
ax2.set_ylabel(r'Analytic one-period upper bound')
ax.set_title('Finite-width swaps: physical error and conservative bound')
l1,a1=ax.get_legend_handles_labels(); l2,a2=ax2.get_legend_handles_labels()
ax.legend(l1+l2,a1+a2,loc='upper left',fontsize=8)
fig.savefig(out/'pulse_width_r3.png',dpi=210)
plt.close(fig)
print('Created:',*(str(p) for p in (out/'echo_r3.png',out/'pulse_width_r3.png')))
