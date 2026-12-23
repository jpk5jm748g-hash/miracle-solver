from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from mpl_toolkits.axes_grid1.inset_locator import inset_axes
ROOT=Path(__file__).resolve().parents[1]
fig,ax=plt.subplots(figsize=(7,4.5),layout='constrained')
p=np.linspace(.1,.9,801)
for K in [8,32,128,512]:
    j=np.arange(K+1);w=j[None,:]*(np.log1p(-p)-np.log(p))[:,None];w=np.exp(w-w.max(1,keepdims=True));m=w@j/w.sum(1)/K
    ax.plot(p,m,label=f'K = {K}')
ax.axvline(.5,ls=':',color='.5',lw=1)
ax.set(xlabel='Boundary measurement-update probability $p$',ylabel=r'$\mathbb{E}S_\alpha/(Ks_\alpha)$',xlim=(.1,.9),ylim=(-.02,1.02))
ax.legend(loc='lower left',fontsize=8)
inset=inset_axes(ax,width='34%',height='39%',loc='upper right',borderpad=1.5)
u=np.linspace(-12,12,401);x=np.zeros_like(u);mask=np.abs(u)>1e-7;x[mask]=1/u[mask]-1/np.expm1(u[mask]);x[~mask]=.5
inset.plot(u,x);inset.set(xlabel='$u$',ylabel='Limit',ylim=(0,1));inset.tick_params(labelsize=7);inset.xaxis.label.set_size(8);inset.yaxis.label.set_size(8)
fig.savefig(ROOT/'figures'/'v15_stationary_scaling.pdf');plt.close(fig)
