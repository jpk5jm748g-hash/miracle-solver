import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
r=json.loads(Path('data/interfaces_R31_certificate.json').read_text())
fig,ax=plt.subplots(1,2,figsize=(10,3.7),layout='constrained')
x=np.array(r['ring_form_factor']['ratios']);ax[0].scatter(np.arange(len(x)),x,s=7,alpha=.6,label='Sampled direction and polarization');ax[0].axhline(16/9,ls='--',label='Rigorous lower bound');ax[0].set(xlabel='Regression sample',ylabel=r'$\sum_h |F_h|^2/(d^2 |q|^2)$',title='Four-type transverse form factor',ylim=(0,8));ax[0].legend(fontsize=8,loc='lower right')
for n in (4,5,6):
 rows=[x for x in r['local_dynamics_chain'] if x['n']==n];ts=[x['t'] for x in rows]; line,=ax[1].plot(ts,[x['error'] for x in rows],marker='o',label=f'{n}-spin error');ax[1].plot(ts,[x['bound'] for x in rows],ls='--',color=line.get_color(),label=f'{n}-spin bound')
ax[1].set(xlabel='Time (dimensionless)',ylabel='Operator-norm difference',title='Local perturbation comparison',yscale='log');ax[1].legend(fontsize=7,ncol=2,loc='upper left');
for a in ax:a.grid(alpha=.18)
fig.savefig('figures/interfaces_R31.png',dpi=180);plt.close(fig)
