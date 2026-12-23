import json,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from r3 import D,F
N=json.loads((D/'r7_neutral.json').read_text());P=json.loads((D/'r7_ports.json').read_text());S=json.loads((D/'r7_system.json').read_text())
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
fig,ax=plt.subplots(1,2,figsize=(7.1,2.9),layout='constrained')
for r in N[:12]:
 if r['T_K']==150:
  ax[0].plot([x['photon_eV']*1000 for x in r['response']],[x['gain_weak_cm'] for x in r['response']],'.-',label=r['kind'])
r=N[-1];ax[0].plot([x['photon_eV']*1000 for x in r['response']],[x['gain_weak_cm'] for x in r['response']],'s--',label='refined selective (2 meV)');ax[0].axhline(0,color='0.4',lw=.7);ax[0].set(xlabel='Photon energy (meV)',ylabel='Illustrative weak gain (cm$^{-1}$)',title='(a) Neutral projected response');ax[0].legend(fontsize=7,loc='lower left')
for d in [2.,4.,6.]:
 r=[x for x in P if x['barrier_um']==d];ax[1].scatter([x['sigma_Sm']/1e7 for x in r],[x['threshold_material_gain_cm'] for x in r],label=f'{d:g} $\\mu$m',s=20)
ax[1].set(xlabel='Drude conductivity ($10^7$ S/m)',ylabel='Outgoing-root gain (cm$^{-1}$)',title='(b) Scalar lossy cavity');ax[1].legend(title='Barrier',fontsize=8);fig.savefig(F/'r7_response_ports.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(5.5,2.8),layout='constrained')
for ns in [8e14,9e14]:
 r=[x for x in S if x['ns']==ns];ax.plot([.25,.5,1],[100*x['lower'] for x in r[::-1]],'o-',label=f'{ns/1e14:g} × $10^{{14}}$ m$^{{-2}}$')
ax.set(xlabel='Fraction of reversible refrigerator COP',ylabel='Robust system WPE (%)',xticks=[.25,.5,1]);ax.legend();fig.savefig(F/'r7_system.pdf');plt.close(fig)
