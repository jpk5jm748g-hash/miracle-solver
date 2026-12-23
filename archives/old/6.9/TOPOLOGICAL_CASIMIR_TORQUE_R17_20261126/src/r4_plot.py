#!/usr/bin/env python3
"""Draw the R4 certified dimensionless ledger (visualization only)."""
from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
p=Path(__file__).resolve().parent.parent
x=json.loads((p/'results/r4_exact_certificate.json').read_text())['certificates']
names=[r'6.5 $\mu$m, $\chi=0.020$',r'7.0 $\mu$m, $\chi=0.020$',r'7.0 $\mu$m, $\chi=0.030$']
vals=[[q['display_decimal'][k] for q in x] for k in ['margin','shape','scattering','high_modes']]
fig,ax=plt.subplots(figsize=(8.7,4.9))
pos=np.arange(3);bottom=np.zeros(3)
for v,label in zip(vals,['Strictly positive remainder','Geometric uncertainty','All-orders dressing','All nonzero Matsubara modes']):
    ax.bar(pos,v,bottom=bottom,label=label,width=0.65)
    bottom+=np.array(v)
for j,c in enumerate(x):
    ax.text(j,bottom[j]+0.025,f'Gamma = {bottom[j]:.5f}',ha='center',fontsize=9)
ax.set_xticks(pos,names)
ax.set_ylim(0,1.16)
ax.set_ylabel(r'Normalized torque budget $\tau /\tau_{\rm ref}$')
ax.set_title('R4 certified all-orders Maxwell torque sign budgets')
ax.legend(loc='upper right',fontsize=8,frameon=False)
fig.tight_layout()
fig.savefig(p/'figures/fig6_r4_certified_budgets.pdf',bbox_inches='tight')
fig.savefig(p/'figures/fig6_r4_certified_budgets.png',dpi=170,bbox_inches='tight')
plt.close(fig)
print('R4 figure built')
