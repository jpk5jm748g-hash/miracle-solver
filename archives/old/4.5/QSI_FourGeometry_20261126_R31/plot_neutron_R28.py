"""Replot QSI-28 finite-matrix regression and deterministic neutron bounds."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
r=json.loads((ROOT/'data/neutron_R28_certificate.json').read_text())
plot=np.asarray(r['plot_rows'],float)
fig,ax=plt.subplots(figsize=(7.2,4.3))
ax.plot(plot[:,0],plot[:,1],marker='o',label='8-spin Gibbs neutron average (beta=0.5)')
ax.plot(plot[:,0],plot[:,3],marker='s',label='Exact sample-specific frame upper bound')
ax.plot(plot[:,0],plot[:,2],linestyle='--',marker='^',label='All-state volume-uniform upper bound')
ax.set(xlabel=r'Energy threshold $\Omega$ (model units)',ylabel=r'BZ-averaged transverse weight $\overline{I}_\perp$')
ax.set_yscale('symlog',linthresh=1e-4)
ax.set_ylim(bottom=-2e-5)
ax.grid(alpha=.25)
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(ROOT/'figures/neutron_R28_BZ.png',dpi=200)
plt.close(fig)
fig,ax=plt.subplots(figsize=(6.8,3.8))
ax.bar(['QSI-27 triangle bound','QSI-28 sharp 6-leaf star'],[36,12])
ax.set(ylabel=r'Universal prefactor in $\mu_2\leq C J_*^2$',title='Finite-temperature, state-independent local spectral second moment')
for i,v in enumerate([36,12]):ax.text(i,v+.7,str(v),ha='center',fontsize=11)
ax.set_ylim(0,44)
fig.tight_layout()
fig.savefig(ROOT/'figures/neutron_R28_star.png',dpi=200)
plt.close(fig)
print('Plotted 2 QSI-28 figures')
if __name__=='__main__':pass
