from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=Path(__file__).resolve().parent/'figures'
x=np.geomspace(1e-4,2,600); u=np.where(x<=.5,x*x,x-.25)
s=np.sqrt(64*x*x-2*u); lo=(2*u/(8*x+s))**2; hi=np.minimum(4,(8*x+s)**2)
fig,ax=plt.subplots(1,2,figsize=(8.8,3.8),layout='constrained')
for a in ax:a.set_xscale('log');a.set_yscale('log');a.set_xlabel(r'$|J_\pm|/J_{zz}$');a.grid(True,which='major',alpha=.25)
ax[0].fill_between(x,u,32*x*x,alpha=.2);ax[0].plot(x,u,label='lower: variational witness');ax[0].plot(x,32*x*x,label='upper: charge parity');ax[0].set_ylabel(r'$-E_0/(N_tJ_{zz})$');ax[0].legend(fontsize=8)
ax[1].fill_between(x,lo,hi,alpha=.2);ax[1].plot(x,lo,label='lower');ax[1].plot(x,hi,label='upper');ax[1].set_ylabel(r'$N_t^{-1}\sum_t\langle Q_t^2\rangle_0$');ax[1].legend(fontsize=8)
fig.savefig(p/'ground_R29_bounds.png',dpi=220);plt.close(fig)
