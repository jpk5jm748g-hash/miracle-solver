import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle, FancyArrowPatch
from pathlib import Path
out=Path(__file__).parent
fig,ax=plt.subplots(1,2,figsize=(9.2,4.6),layout='constrained')
for a in ax:
    a.set_aspect('equal'); a.set_xlabel(r'$k_0 x$'); a.grid(alpha=.15)
a=ax[0]; a.set_title('Plan view: source and material geometry',fontsize=11)
for rad,fc in [(0.30,'#bc8a43'),(0.20,'white')]: a.add_patch(Circle((0,0),rad,facecolor=fc,edgecolor='#73501f',lw=1.2))
phi=np.arange(32)*2*np.pi/32
for j,p in enumerate(phi):
    a.add_patch(Circle((1.25*np.cos(p),1.25*np.sin(p)),.026,fc=['#224e82','#b54147'][j%2],ec='none'))
a.plot([0,1.25],[0,0],color='#444444',lw=.9,ls='--'); a.text(.68,.075,'$R_e=1.25$',fontsize=9)
a.annotate('Au torus',xy=(.25,.1),xytext=(.48,.52),arrowprops=dict(arrowstyle='-',color='.3'),fontsize=9)
a.text(0,-1.55,'Blue/red: opposite transition phases',ha='center',fontsize=9)
a.set(xlim=(-1.65,1.65),ylim=(-1.72,1.48),ylabel=r'$k_0 y$')
a=ax[1]; a.set_title('Meridional section: free-space output',fontsize=11);a.set_ylabel(r'$k_0 z$')
for x in [-.25,.25]: a.add_patch(Circle((x,0),.05,fc='#bc8a43',ec='#73501f'))
for x in [-1.25,1.25]:
    a.add_patch(Circle((x,0),.024,fc='#224e82',ec='none'));a.annotate('',xy=(x,.23),xytext=(x,-.06),arrowprops=dict(arrowstyle='->',color='#224e82',lw=1.8))
a.annotate('$a=0.05$',xy=(.25,.05),xytext=(.40,.37),arrowprops=dict(arrowstyle='-',color='.3'),fontsize=9)
a.text(0,-.19,'$R_t=0.25$',ha='center',fontsize=9)
for ang in [30,60,90,120,150]:
    r=np.deg2rad(ang); a.add_patch(FancyArrowPatch((.43*np.cos(r),.43*np.sin(r)),(.84*np.cos(r),.84*np.sin(r)),arrowstyle='->',mutation_scale=10,color='#188277',lw=1.1))
a.text(0,.97,'Mode-matched far-field channel',ha='center',fontsize=9,color='#11675c')
a.text(0,-.55,'Local radial source support: $\\delta=0.01$\nNo physical collection optic specified',ha='center',fontsize=9)
a.set(xlim=(-1.65,1.65),ylim=(-.83,1.2))
fig.savefig(out/'r05_blueprint.pdf',bbox_inches='tight'); plt.close(fig)
