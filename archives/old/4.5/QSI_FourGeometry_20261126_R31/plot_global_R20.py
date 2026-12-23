"""Plot exact analytical envelopes; no simulation data in this figure."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
x=np.linspace(0,0.10,1201)
quad=np.minimum(4,576*x*x)
linear=np.minimum(4,12*x)
fig,ax=plt.subplots(figsize=(7,3.7))
ax.plot(x,quad,label=r'QSI-20: $\min(4,576\epsilon^2)$',linewidth=2)
ax.plot(x,linear,label=r'energy-norm: $\min(4,12\epsilon)$',linewidth=2,linestyle='--')
ax.plot(x,np.minimum(quad,linear),label=r'combined certified envelope',linewidth=2.6,linestyle=':')
ax.set(xlabel=r'exchange anisotropy $\epsilon=|J_{\pm}|/J_{zz}$',
       ylabel=r'upper bound on $N_t^{-1}\sum_t\langle Q_t^2\rangle$',
       xlim=(0,0.10),ylim=(0,4.1))
ax.grid(alpha=.3)
ax.legend(loc='upper left',fontsize=9)
fig.tight_layout()
out=Path(__file__).parent/'figures'/'global_charge_R20.png'
fig.savefig(out,dpi=220)
print(out)
