#!/usr/bin/env python3
"""Generate R09 reproducible diagnostic figures from saved numerical results."""
from pathlib import Path
import json,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
B=Path(__file__).resolve().parent.parent;F=B/'figures';R=B/'results'
F.mkdir(exist_ok=True)
r=json.load(open(R/'r09_dynamic_ward.json'))
rows=[x for x in r['finite_q'] if x['q_theta_grid'][0]==0 and x['q_theta_grid'][2]==0]
xx=np.array([x['q_phys_rad'][1] for x in rows]); yy=np.array([x['dressed_over_reference'] for x in rows]);
fig,ax=plt.subplots(figsize=(8.8,4.6));ax.plot(xx,yy,'o-',lw=2,label='Dressed / Einstein at $i\\nu_1$');ax.axhline(1,ls='--',lw=1,label='Reference');ax.set(xlabel=r'$q_y$ (radians)',ylabel='Propagator ratio',title='R09: phonon screening changes the retarded pairing kernel');ax.set_ylim(0,1.08);ax.grid(alpha=.18);ax.legend(loc='lower right');fig.tight_layout();fig.savefig(F/'r09_dynamic_kernel.pdf');fig.savefig(F/'r09_dynamic_kernel.png',dpi=160);plt.close(fig)
q=json.load(open(R/'r09_static_screen.json'))['points']; names=['forward','old_sampled_peak','antiferro_corner','optimized_from_1d_integral'];
fig,ax=plt.subplots(figsize=(8.8,4.6));ax.bar(np.arange(4),[q[k]['Omega_b_eV'] for k in names]);ax.axhline(1.,ls='--',label='1 eV guide');ax.set_xticks(np.arange(4),['Forward','Old grid peak','Corner','Exploratory max']);ax.set(ylabel='Bare optical energy scale (eV)',title='R09: continuous-integral susceptibility at selected momenta');ax.set_ylim(0,1.10);ax.legend(loc='upper left');fig.tight_layout();fig.savefig(F/'r09_bare_momentum.pdf');fig.savefig(F/'r09_bare_momentum.png',dpi=160);plt.close(fig)
s=json.load(open(R/'r09_full_grid_pairing.json'));data=s['grid_runs'];
if not any(v['N_theta']==96 for v in data):
    data.append(json.load(open(R/'r09_grid_96.json')))
nn=np.array([x['N_theta'] for x in data]);aa=np.array([x['reference_first_rayleigh'] for x in data]);bb=np.array([x['dressed_first_rayleigh'] for x in data]);
fig,ax=plt.subplots(figsize=(8.8,4.6));ax.plot(nn,aa,'o-',label='Prescribed Einstein pole');ax.plot(nn,bb,'s-',label='Dynamically screened propagator');ax.axhline(1,ls='--',label='Linear pairing threshold');ax.set(xlabel='Reduced electronic grid resolution $N$ ($4N \\times N \\times N$ physical q grid)',ylabel='First-frequency pairing Rayleigh quotient',title='R09: screened interaction removes the earlier trial-vector certificate');ax.grid(alpha=.18);ax.legend(loc='center right');fig.tight_layout();fig.savefig(F/'r09_pairing_certificate_regression.pdf');fig.savefig(F/'r09_pairing_certificate_regression.png',dpi=160);plt.close(fig)
print('R09_FIGURES_OK',*[p.name for p in F.glob('r09_*.pdf')])
