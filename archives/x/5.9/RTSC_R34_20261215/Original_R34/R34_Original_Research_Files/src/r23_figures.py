#!/usr/bin/env python3
from pathlib import Path
import json, numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
BASE=Path(__file__).resolve().parent.parent
OUT=BASE/'figures';OUT.mkdir(exist_ok=True)
a=json.loads((BASE/'results/r23_pair_tunneling.json').read_text())
fa=a['analytic'];rows=a['finite_holstein_dimer_ED_local_profile']
plt.rcParams.update({'font.size':9,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
fig,ax=plt.subplots(figsize=(6.5,3.6))
ax.axhline(fa['J_per_t2_eV_inv'],color='#176084',lw=2,label='All virtual phonons: exact order $t^2$')
ax.axhline(fa['projected_J_per_t2_eV_inv'],color='#b25c3b',lw=1.8,ls='--',label='Vacuum-projected order $t^2$')
for M in (12,16,20):
 z=sorted([r for r in rows if r['oscillator_states_per_site']==M],key=lambda r:r['t_eV'])
 ax.plot([v['t_eV'] for v in z],[v['J_over_t2'] for v in z],'o-',ms=4,label=f'Dimer ED / phonon cutoff {M}')
ax.set(xlabel='Bare electron hopping $t$ (eV)',ylabel=r'Pair transfer coefficient $J/t^2$ (eV$^{-1}$)',ylim=(0.05,0.38),title='Virtual phonons reduce pair mobility in the R21 interaction')
ax.legend(fontsize=7.1,frameon=False,loc='upper right');fig.tight_layout();fig.savefig(OUT/'r23_virtual_pair_tunneling.pdf');plt.close(fig)

# Direct 3D 8-cell two-channel finite-phonon calculation
b=json.loads((BASE/'results/r23_3d_unprojected_cluster.json').read_text())
z=b['boson_total_cutoff_variation']
m=np.array([q['boson_total_Nmax'] for q in z]); E=np.array([q['ground_energy_eV'] for q in z]);p=np.array([q['pair_lambda_max'] for q in z]);edge=np.array([q['probability_total_boson_at_cutoff'] for q in z]);
fig,(ax,ax2)=plt.subplots(1,2,figsize=(7.1,3.4))
ax.plot(m,E,'o-',color='#176084');ax.set(xlabel='Total phonon occupation cutoff $M$',ylabel='Ground energy (eV)',title='Unprojected 3D two-channel cluster');ax.grid(alpha=.15)
ax2.semilogy(m,edge,'o-',color='#b25c3b',label='Boson boundary weight');ax2.set(xlabel='Total phonon occupation cutoff $M$',ylabel='Weight at bosonic truncation boundary',title='Finite-Fock truncation audit');ax2.grid(alpha=.15);fig.tight_layout();fig.savefig(OUT/'r23_3d_cluster_cutoffs.pdf');plt.close(fig)

# exact finite-T full Fock atomic comparator and thermodynamic seam bound
atom=json.loads((BASE/'results/r23_atomic_bulk.json').read_text())
ll=np.array([r['L'] for r in atom['seam_free_energy_bound_table']]); bb=np.array([r['max_full_seam_flux_difference_free_energy_per_cell_eV_0_to_quarter'] for r in atom['seam_free_energy_bound_table']]);
fig,(ax,ax2)=plt.subplots(1,2,figsize=(7.2,3.5))
ax.bar(['empty','single','local pair'],[float(atom['p_empty']),float(atom['p_one']),float(atom['p_double'])],color=['#b8b8b8','#c08c64','#176084'])
ax.set(ylabel='300 K local probability',title='Exact atomic limit at 1.28 electrons/site',ylim=(0,.7));
ax.text(0.02,.95,'Meissner stiffness = 0 exactly',transform=ax.transAxes,va='top',fontsize=8)
ax2.loglog(ll,bb,'o-',label='Rigorous seam flux free-energy bound');ax2.loglog(ll,bb[0]*ll[0]/ll,ls=':',label=r'$L^{-1}$ envelope');ax2.set(xlabel='Cubic lattice side length $L$',ylabel='Flux-induced free energy bound (eV/cell)',title='Full-Fock two-channel 3D flux bound');ax2.grid(alpha=.15);ax2.legend(fontsize=7,frameon=False)
fig.tight_layout();fig.savefig(OUT/'r23_atomic_flux_controls.pdf');plt.close(fig)
print('R23_FIGURES_OK',*[str(x) for x in sorted(OUT.glob('r23_*pdf'))],sep='\n')
