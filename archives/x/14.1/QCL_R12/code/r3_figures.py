import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from r3 import D,F
p=json.loads((D/'r3_transport.json').read_text())
fig,ax=plt.subplots(figsize=(6.9,3.1))
for x in p:
 if x['tag']=='THz' and x['periods']==9 and x['dx_nm']>.04: ax.plot([y*1000 for y in x['spectrum_energy_eV']],x['spectrum_gain_cm'],label=f"{x['T_K']} K")
ax.axhline(17.0,color='k',ls=':',label='illustrative loss 17/cm');ax.set(xlabel='Photon energy (meV)',ylabel='Material gain (1/cm)');ax.legend(fontsize=8,ncol=2);fig.tight_layout();fig.savefig(F/'r3_gain.pdf');plt.close(fig)
p=json.loads((D/'r3_coupled.json').read_text());fig,ax=plt.subplots(figsize=(6.9,3.1));R=p['R_interval_float'][0]
for N in [100,200,300,369]:
 x=next(x for x in p['rows'] if x['N']==N and x['alpha']==20);ax.plot([z['T'] for z in x['ops']],[z['T']-77-R*z['heat'] for z in x['ops']],'-o',label=f'{N} periods')
ax.axhline(0,color='k',lw=.8);ax.set(xlabel='Lattice temperature (K)',ylabel='Heat-balance residual (K)');ax.legend(fontsize=8);fig.tight_layout();fig.savefig(F/'r3_coupled.pdf');plt.close(fig)
