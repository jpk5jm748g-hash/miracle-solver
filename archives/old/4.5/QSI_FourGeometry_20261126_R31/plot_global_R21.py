#!/usr/bin/env python3
"""Plot analytical time-uniform envelopes (not simulated dynamics)."""
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
p=Path(__file__).resolve().parent/'figures'/'global_charge_R21.png'
eps=np.linspace(0,0.18,720)
plt.figure(figsize=(7.1,4.35))
plt.plot(eps,np.minimum(4,576*eps**2),label='R20: 576 epsilon^2 (capped at 4)',lw=1.7,ls='--')
plt.plot(eps,np.minimum(4,256*eps**2),label='R21: 256 epsilon^2 (capped at 4)',lw=2)
plt.plot(eps,np.minimum(4,12*eps),label='Direct energy norm: 12 epsilon',lw=1.5,ls=':')
plt.plot(eps,np.minimum.reduce([4*np.ones_like(eps),12*eps,256*eps**2]),
         label='Strongest certified envelope',lw=2.4)
plt.xlabel(r'$\epsilon=|J_{\pm}|/J_{zz}$')
plt.ylabel(r'Upper bound on $N_t^{-1}\sum_t\langle Q_t^2\rangle$')
plt.title('Microscopic all-time charge-density bounds (uniform bonds)')
plt.xlim(0,0.18);plt.ylim(0,4.2)
plt.legend(fontsize=8,loc='upper left')
plt.grid(alpha=.2)
plt.tight_layout()
plt.savefig(p,dpi=210)
print('Saved',p)
