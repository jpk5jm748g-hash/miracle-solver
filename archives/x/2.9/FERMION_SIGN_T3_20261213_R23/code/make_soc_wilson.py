import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
out=Path(__file__).resolve().parent.parent/'figures'/'soc_wilson_20261119.pdf'
fig,ax=plt.subplots(figsize=(7.5,3.4))
ax.set_xlim(-.5,8.3); ax.set_ylim(-.4,3.0); ax.axis('off')
xy=[(1,0.4),(4,0.4),(4,2.5),(1,2.5)]
for x,y in xy:ax.plot(x,y,'o',ms=10,color='#22394D',zorder=5)
for i,j,la in [(0,1,r'$G_x$'),(1,2,r'$G_y$'),(3,2,r'$G_x^{-1}$'),(0,3,r'$G_y^{-1}$')]:
    x0,y0=xy[i];x1,y1=xy[j]
    ax.annotate('',(x1,y1),(x0,y0),arrowprops=dict(arrowstyle='-|>',color='#407BA7',linewidth=2.2,mutation_scale=13))
    ax.text((x0+x1)/2+(0.19 if x0==x1 else 0), (y0+y1)/2+(0.12 if y0==y1 else 0),la,ha='center',fontsize=13)
ax.text(2.5,1.45,r'$W_{xy}=G_xG_yG_x^{-1}G_y^{-1}$',ha='center',fontsize=11)
ax.text(2.5,1.05,r'$\frac{1}{2}\mathrm{tr}\,W_{xy}=0.96765556$',ha='center',fontsize=11)
ax.plot([5.35,5.35],[-.05,2.7],color='.65',lw=1)
ax.text(6.75,2.25,r'$T^3$ seam',ha='center',fontsize=14,fontweight='bold')
ax.add_patch(plt.Circle((6.8,1.2),.72,fill=False,lw=2.4,ec='#407BA7'))
ax.plot([6.8,6.8],[.48,1.92],lw=2.1,color='#A25A45',ls='--')
ax.text(6.8,1.2,r'$-I_2$',ha='center',va='center',fontsize=14,color='#A25A45')
ax.text(6.8,.03,r'$\mathrm{Z}_2$ holonomy',ha='center',fontsize=12)
fig.tight_layout(pad=.4);fig.savefig(out,bbox_inches='tight');print(out)
