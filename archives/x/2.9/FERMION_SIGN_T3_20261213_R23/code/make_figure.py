#!/usr/bin/env python3
"""Generate an original, schematic (not data-derived) figure for the manuscript."""
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Circle

base = Path(__file__).resolve().parent.parent
fig, axs = plt.subplots(1, 2, figsize=(10.8, 4.0))
ax=axs[0]
theta=np.linspace(0,2*np.pi,600)
ax.fill(1.6*np.cos(theta),1.1*np.sin(theta),alpha=.08,color='#557aa3')
ax.plot(1.6*np.cos(theta),1.1*np.sin(theta),lw=1.5,color='#7b8490')
ax.plot(.86*np.cos(theta),.53*np.sin(theta),lw=1,color='#7b8490')
N=7
xy=np.column_stack([1.23*np.cos(2*np.pi*np.arange(N)/N),.80*np.sin(2*np.pi*np.arange(N)/N)])
for i in range(N):
    j=(i+1)%N
    a,b=xy[i],xy[j]
    isseam=i==N-1
    ax.plot([a[0],b[0]],[a[1],b[1]],ls='--' if isseam else '-',color='#b25643' if isseam else '#2f5877',lw=2.5 if isseam else 1.5,zorder=2)
ax.scatter(xy[:,0],xy[:,1],s=78,facecolor='#f2f5f8',edgecolor='#2c4050',zorder=3)
for i,(x,y) in enumerate(xy):
    ax.text(x,y,str(i),ha='center',va='center',fontsize=8,zorder=4)
ax.text(-.15,1.34,r'$\gamma_x \subset T^3$',ha='center',fontsize=13)
ax.annotate(r'$q=-1$',xy=tuple((xy[-1]+xy[0])/2),xytext=(1.55,-1.3),
    arrowprops={'arrowstyle':'->','color':'#b25643'},fontsize=11,color='#8e3d2b')
ax.text(-1.66,-1.48,r'$W_{\uparrow}(\gamma_x)=-e^{i\theta_x}$',fontsize=12)
ax.text(-1.66,-1.8,r'$W_{\downarrow}(\gamma_x)=-e^{-i\theta_x}$',fontsize=12)
ax.set(xlim=(-2.05,2.05),ylim=(-2,1.7),aspect='equal')
ax.axis('off')
ax.set_title('(a) Solid-torus core and a $\\mathrm{Z}_2$ seam',fontsize=12)
ax=axs[1]
ax.axis('off')
ax.text(.48,.85,'Gaussian auxiliary fields',ha='center',fontsize=13)
ax.text(.48,.72,r'$\phi_{x\ell}\sim\mathrm{N}(0,1)$',ha='center',fontsize=13)
ax.text(.48,.51,r'$B_{\downarrow}=B_{\uparrow}^{*}$',ha='center',fontsize=18,color='#225c78')
ax.text(.48,.30,r'$\det(I+B_{\uparrow})\,\det(I+B_{\downarrow})$',ha='center',fontsize=13)
ax.text(.48,.15,r'$=\left|\det(I+B_{\uparrow})\right|^{2}\geq0$',ha='center',fontsize=14,color='#386d37')
ax.annotate('',xy=(.48,.59),xytext=(.48,.66),arrowprops={'arrowstyle':'->','lw':1.5})
ax.annotate('',xy=(.48,.37),xytext=(.48,.45),arrowprops={'arrowstyle':'->','lw':1.5})
ax.set_xlim(0,1); ax.set_ylim(0,1)
ax.set_title('(b) Configuration-wise determinant pairing',fontsize=12)
fig.subplots_adjust(wspace=.05,top=.89,bottom=.06,left=.03,right=.98)
fig.savefig(base/'figures'/'holonomy_and_determinants.pdf',bbox_inches='tight')
fig.savefig(base/'figures'/'holonomy_and_determinants.png',dpi=180,bbox_inches='tight')
print('figure generated')
