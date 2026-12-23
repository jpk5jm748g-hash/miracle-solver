#!/usr/bin/env python3
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
x=np.linspace(-0.2,1.2,500)
fig,ax=plt.subplots(figsize=(7.5,3.6))
for n in (0,1):
    energy=(n-x)**2/10.0
    ax.plot(x,energy,linewidth=2,label=f'Fluxoid sector n={n}')
ax.axvline(.5,color='gray',lw=1,ls='--')
ax.annotate('Exact sector crossing: $\\Phi_{\\rm ext}=\\Phi_0/2$',xy=(.5,.025),xytext=(.65,.09),fontsize=9,arrowprops=dict(arrowstyle='->',lw=1))
ax.set(xlabel=r'Applied flux $\Phi_{\mathrm{ext}}/\Phi_0$',ylabel=r'Energy in units of $\Phi_0^2/L$',title='Exact London thin-ring fluxoid benchmark')
ax.grid(alpha=.18);ax.legend(loc='upper center',fontsize=9);fig.tight_layout()
fig.savefig(ROOT/'figures/r11_fluxoid.pdf',bbox_inches='tight');plt.close(fig)
res=json.loads((ROOT/'r11_results.json').read_text())['bdg']
values=[res['gap_unperturbed'],res['gap_lower_bound'],res['gap_perturbed']]
fig,ax=plt.subplots(figsize=(7.2,3.1))
ax.bar(range(3),values,width=.6)
ax.set_xticks(range(3));ax.set_xticklabels(['Reference gap','Weyl-certified bound','Direct perturbed gap'])
ax.set_ylim(.14775,.14814)
for i,v in enumerate(values): ax.text(i,v+.000008,f'{v:.9f}',ha='center',fontsize=9)
ax.set_ylabel('Minimum positive BdG energy / t (synthetic units)');ax.grid(axis='y',alpha=.2)
fig.tight_layout();fig.savefig(ROOT/'figures/r11_spectral_budget.pdf',bbox_inches='tight');plt.close(fig)
print('R11 vector PDF figures created')
