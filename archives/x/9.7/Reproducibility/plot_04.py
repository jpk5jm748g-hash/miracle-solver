from pathlib import Path
import json, numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parent
R=json.loads((P/'verification_10.json').read_text())
base=R['R50_baseline_12gate_instrument_numerical_bound']
C=R['smoothing_unitary_error_slope_per_second']
s=np.linspace(0,17,1701)
fig,ax=plt.subplots(figsize=(6.7,3.8))
ax.plot(s,base+24*C*s*1e-12,label='Angular + rigorous smoothing bound')
ax.axhline(0.01, linestyle='--',label='Instrument tolerance 0.01')
ax.axvline(5.,linestyle=':',label='Illustration: 5 ps')
ax.set(xlabel='Gaussian smoothing scale $\\sigma$ (ps)',ylabel='Upper estimate / bound',title='12-gate angular-model error budget')
ax.legend(fontsize=8)
ax.grid(True,alpha=.25)
fig.tight_layout()
fig.savefig(P/'figure_30_gaussian_budget.pdf');fig.savefig(P/'figure_30_gaussian_budget.png',dpi=190);plt.close(fig)
O=json.loads((P/'ac_control_optimized.json').read_text());v=np.array(O['control_nu_fraction']);dt=O['T_seconds']/len(v);B=O['beta_max_V']*dt*np.r_[0,v.cumsum()]
t=np.linspace(0,O['T_seconds']*1e3,len(B))
fig,ax=plt.subplots(figsize=(6.7,3.8))
ax.plot(t,B*1e12,label='$B(t)=\\int^t \\beta(s)ds$')
ax.axhline(0,linestyle='--')
ax.set(xlabel='Time within one gate (ms)',ylabel='Cumulative voltage area (pV s)',title='Zero-area gate and transient ion gauge potential')
ax.grid(True,alpha=.25)
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(P/'figure_31_ion_cumulative.pdf');fig.savefig(P/'figure_31_ion_cumulative.png',dpi=190);plt.close(fig)
print('Created R51 plots')
