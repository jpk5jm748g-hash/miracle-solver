#!/usr/bin/env python3
"""Finite 66-state ED for visualization ONLY, not proof."""
import sys, numpy as np, json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.linalg import eigh
from ed_fci import fock_hamiltonian
ROOT=Path(__file__).resolve().parent.parent
n=241
rows=[]
for j,theta in enumerate(np.linspace(0,2*np.pi,n)):
    H=fock_hamiltonian(2,3,2,2,1,theta_y=theta).toarray()
    ew=eigh(H,eigvals_only=True,subset_by_index=(0,5),check_finite=False)
    rows.append([theta]+list(ew))
rows=np.asarray(rows)
np.savetxt(ROOT/'results/R03_flux_levels_2x3.csv',rows,delimiter=',',header='theta_y,E1,E2,E3,E4,E5,E6',comments='')
plt.rcParams.update({'font.size':10,'mathtext.fontset':'dejavusans'})
fig,ax=plt.subplots(figsize=(6.9,3.65))
colors=['#0C3949','#C06036','#6F8292','#529B8C','#777A8A','#C0AD60']
for k,c in enumerate(colors):
    ax.plot(rows[:,0]/np.pi, rows[:,k+1],color=c,linewidth=1.3 if k<4 else 1.0,label=rf'$E_{k+1}$')
ax.axvline(1,alpha=.5,color='black',ls='--',linewidth=.8)
ax.scatter([1,1],[rows[n//2,1],rows[n//2,2]],marker='o',s=23,facecolor='white',edgecolor='black',zorder=5)
ax.annotate('exact doublet\nat $\\theta_y=\\pi$',(1,-4.2828),xytext=(1.12,-4.8),fontsize=9,arrowprops={'arrowstyle':'->','lw':.8})
ax.set(xlim=(0,2),xlabel=r'$\theta_y/\pi$',ylabel='Energy (hopping units)',title='Two interacting electrons on a 2 × 3 torus')
ax.set_xticks([0,.5,1,1.5,2]); ax.grid(alpha=.16)
ax.legend(loc='upper right',ncol=3,frameon=False,fontsize=8)
fig.tight_layout()
fig.savefig(ROOT/'figures/Fig5_exact_pi_doublet_R03.pdf',bbox_inches='tight')
fig.savefig(ROOT/'figures/Fig5_exact_pi_doublet_R03.png',dpi=175,bbox_inches='tight')
plt.close(fig)
summary={'curve_points':n,'plot':'numerical only','max_hermiticity_error':'verified by source matrix generator',
 'zero_flux_gap1_numeric':float(rows[0,2]-rows[0,1]),'pi_flux_gap1_numeric':float(rows[n//2,2]-rows[n//2,1]),
 'pi_flux_gap2_numeric':float(rows[n//2,3]-rows[n//2,2]),'pi_flux_E12_numeric':float(rows[n//2,1])}
(ROOT/'results/R03_figure_metrics.json').write_text(json.dumps(summary,indent=2)+'\n')
print(json.dumps(summary,indent=2))
