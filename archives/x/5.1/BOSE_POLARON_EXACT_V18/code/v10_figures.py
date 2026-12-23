from pathlib import Path
import json,numpy as np,pandas as pd,matplotlib.pyplot as plt
root=Path(__file__).resolve().parents[1]; out=root/'verification/v10'
a=json.loads((out/'THERMAL_RF_MC.json').read_text()); fig,ax=plt.subplots(figsize=(6.2,3.8));
for d in a:
 t=np.array([0]+[x['t'] for x in d['rows']]); y=np.array([1]+[x['laplace'] for x in d['rows']]); lo=np.array([1]+[x['CI'][0] for x in d['rows']]);hi=np.array([1]+[x['CI'][1] for x in d['rows']]); ax.errorbar(t,y,yerr=[y-lo,hi-y],marker='o',capsize=3,label=f"N = {d['N']}")
ax.set(xlabel='Imaginary time s',ylabel=r'$S_\beta(s)$',ylim=(0,1.06));ax.legend();fig.tight_layout();fig.savefig(root/'figures/v10_thermal_rf.pdf');plt.close(fig)
d=pd.read_csv(out/'PUBLIC_WEAK_LINE_FITS.csv');d=d[d.chi2_dof<=5]; fig,ax=plt.subplots(figsize=(6.2,3.8))
for r,g in d.groupby('res'):ax.errorbar(g.kn_a,g.center,yerr=g.center_se,fmt='o',ms=3,alpha=.7,label=f'{r} G')
x=np.linspace(-.52,.52,200);ax.plot(x,4/(3*np.pi)*x,label='Mean-field reference');ax.plot(x,.42923918613790335*x,'--',label='Fit: |1/(kn a)| ≥ 4');ax.set(xlabel=r'$k_n a$',ylabel=r'$E_p/E_n$');ax.legend(fontsize=8);fig.tight_layout();fig.savefig(root/'figures/v10_public_weak.pdf');plt.close(fig)
