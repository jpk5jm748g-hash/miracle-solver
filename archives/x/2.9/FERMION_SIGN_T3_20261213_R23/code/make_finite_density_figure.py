#!/usr/bin/env python3
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import numpy as np
from pathlib import Path

fig,ax=plt.subplots(1,2,figsize=(11.0,4.1))
a=ax[0]
for iy in range(3):
    for iz in range(3):
        x=iz;y=2-iy
        a.add_patch(Circle((x,y),radius=.25,fill=False,linewidth=1.7))
        a.scatter([x],[y],s=10,zorder=5)
        if iz<2:a.plot([x+.25,x+.75],[y,y],ls=':',alpha=.7,linewidth=1.5)
        if iy<2:a.plot([x,x],[y-.25,y-.75],ls=':',alpha=.7,linewidth=1.5)
a.text(1,-.65,r'9 rings, each with $w=4$, $k_{\uparrow}=k_{\downarrow}=2$',ha='center',fontsize=9)
a.text(1,-.94,'Local $x$-hopping; transverse density coupling $J$',ha='center',fontsize=9)
a.set(xlim=(-.6,2.6),ylim=(-1.08,2.5),aspect='equal',title='(a) Finite-density array on $T^3$')
a.set_xticks([]);a.set_yticks([])
b=ax[1]
x=np.linspace(0,.38,250)
a_curve=4*np.tanh(x)
b.plot(x,a_curve,linewidth=2.0,label=r'$\alpha=4\tanh(\beta w J_{\max})$')
b.axhline(1,ls='--',lw=1.3,label='Dobrushin threshold')
critical=float(np.arctanh(.25))
b.axvline(critical,ls=':',lw=1.3,label=rf'$\operatorname{{arctanh}}(1/4)={critical:.3f}$')
b.plot([.9*4*.043],[4*np.tanh(.9*4*.043)],'o',markersize=7,label='36-site validation')
b.set(xlabel=r'$\beta w J_{\max}$',ylabel=r'$\alpha$',title='(b) Certified mixing domain',ylim=(0,1.55))
b.legend(fontsize=8,loc='upper left')
fig.tight_layout(pad=1.3)
out=Path('figures');out.mkdir(exist_ok=True)
fig.savefig(out/'finite_density_mixing.pdf',bbox_inches='tight')
fig.savefig(out/'finite_density_mixing.png',dpi=165,bbox_inches='tight')
print(out/'finite_density_mixing.pdf')
