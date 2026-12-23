#!/usr/bin/env python3
import json
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parents[1]
p=json.loads((root/'results'/'verification_r8.json').read_text())
Gd=p['parameters']['gamma_down'];Gu=p['parameters']['gamma_up'];G=Gd+Gu
z=(Gd-Gu)/G;tt=p['parameters']['t'];zt=p['gauge_Z_direct'];z0=z+(zt-z)*np.exp(G*tt)
times=np.linspace(0,8,400)
fig,ax=plt.subplots(figsize=(7.2,3.9))
for up in (0.09,0.16,0.31):
    z_inf=(Gd-up)/(Gd+up)
    ax.plot(times,z_inf+(z0-z_inf)*np.exp(-(Gd+up)*times),label=rf'$\gamma_\uparrow={up}$')
ax.scatter([tt],[zt],s=46,marker='o',edgecolor='black',facecolor='white',zorder=4,label='6-qubit GKSL audit')
ax.set_xlabel('Time, $t$ ($\hbar=1$)')
ax.set_ylabel(r'Gauge $\langle Z_1^g(t)\rangle$')
ax.set_title('Nonunital gauge relaxation with conserved logical energy')
ax.grid(alpha=0.25)
ax.legend(ncol=2,fontsize=8)
fig.tight_layout()
fig.savefig(root/'figures'/'r8_nonunital_gauge_relax.png',dpi=175)
plt.close(fig)
print('figure generated')
