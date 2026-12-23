import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parents[1]
d=json.loads((root/'results/r11_cubic_green_and_torque.json').read_text())
ls=np.array(sorted(map(float,d['checks'].keys())))
a=np.array([d['checks'][str(int(x))]['scaled_coefficient'] for x in ls])
lead=d['checks']['80']['asymptotic_coeff']
fig,ax=plt.subplots(figsize=(6.2,3.5))
ax.plot(ls,a,'o-',label='Direct Gaussian-Ewald integral')
ax.axhline(lead,linestyle='--',label=r'Analytic $L\to\infty$ coefficient')
ax.set_xlabel(r'Cubic cell period $L$ ($\mu$m)')
ax.set_ylabel(r'$(L/d)^3(\tau_{L,0}^{(2)}-\tau_{\infty,0}^{(2)})/\tau_{\rm ref}$')
ax.set_title('Cubic-image static Born torque correction')
ax.legend(frameon=False,fontsize=8)
fig.tight_layout()
fig.savefig(root/'figures/fig13_r11_cubic_leading.pdf')
plt.close(fig)
