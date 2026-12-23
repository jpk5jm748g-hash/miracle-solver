from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle, FancyArrowPatch, Polygon, FancyBboxPatch
D=Path(__file__).resolve().parent
fig=plt.figure(figsize=(10,6.4),facecolor='white')
ax=fig.add_axes([.06,.37,.46,.52]); ax.set_aspect('equal'); ax.axis('off'); ax.set_xlim(-1.58,1.58); ax.set_ylim(-1.58,1.58)
ax.add_patch(Circle((0,0),.30,color='#ba963d')); ax.add_patch(Circle((0,0),.20,color='white'))
a=np.arange(32)*2*np.pi/32
ax.scatter(1.25*np.cos(a),1.25*np.sin(a),s=35,c=np.where(np.arange(32)%2==0,'#245f93','#b3433b'),zorder=3)
ax.plot([0,1.25],[0,0],ls='--',c='#536475',lw=1);ax.text(.70,.08,'308.3 nm',ha='center',fontsize=9)
ax.annotate('Au torus',xy=(0,.30),xytext=(.4,.70),arrowprops={'arrowstyle':'->','color':'#645321'},fontsize=10)
ax.set_title('A | Top view: alternating collective phase',loc='left',fontsize=12,fontweight='bold',pad=3)
ax.text(0,-1.5,'32 axial transitions; opposite phase on adjacent sites',ha='center',fontsize=9)
ax=fig.add_axes([.54,.37,.41,.52]);ax.set_xlim(-1.8,1.8);ax.set_ylim(-1.65,1.65);ax.axis('off');ax.set_aspect('equal')
for s in [-1,1]:
    ax.add_patch(Polygon([[0,0],[-1.5,s*.87],[1.5,s*.87]],closed=True,color='#dcecf8',alpha=.9))
    ax.plot([-1.5,1.5],[s*.87,s*.87],color='#245f93',lw=3)
    ax.annotate('',xy=(0,s*1.48),xytext=(0,s*.18),arrowprops={'arrowstyle':'-|>','lw':1.4,'color':'#245f93'})
    ax.text(0,s*1.03,'matched port',ha='center',va='center',fontsize=9,color='#245f93')
ax.plot([-1.25,1.25],[0,0],c='#7a8790',lw=.8)
for x in [-1.25,1.25]: ax.scatter(x,0,s=55,color='#245f93',zorder=4)
for x in [-.25,.25]:ax.add_patch(Circle((x,0),.05,color='#ba963d',zorder=4))
ax.text(0,.55,'60° half-angle',ha='center',fontsize=9);ax.text(0,-1.55,'NA = 0.866 per cone; ideal angular acceptance',ha='center',fontsize=9)
ax.set_title('B | Section: opposed collection cones',loc='left',fontsize=12,fontweight='bold',pad=3)
ax=fig.add_axes([.06,.07,.88,.23]);ax.axis('off');ax.set_xlim(0,1);ax.set_ylim(0,1)
labels=[('Write','b mode'),('Phase pulse','g V, t = π/2g'),('Store','d mode'),('Phase pulse','g V, t = π/2g'),('Read','b mode')]
for i,(h,t) in enumerate(labels):
    x=.015+i*.20
    ax.add_patch(FancyBboxPatch((x,.39),.17,.42,boxstyle='round,pad=.008',fc='#eef3f7' if i!=2 else '#e2eee7',ec='#55728a',lw=.9))
    ax.text(x+.085,.66,h,ha='center',fontsize=10,fontweight='bold');ax.text(x+.085,.49,t,ha='center',fontsize=8.8)
    if i<4:ax.annotate('',xy=(x+.198,.60),xytext=(x+.174,.60),arrowprops={'arrowstyle':'->','lw':1.2,'color':'#55728a'})
ax.text(.015,.13,'Control requirement: alternating site detunings; g = 10⁴ Γ₀ (model input). No electrode or lens fabrication validation.',fontsize=9.2,color='#34465a')
fig.text(.06,.96,'R06  |  Collective quantum radiation — proposed architecture',fontsize=16,fontweight='bold',color='#243c50')
fig.text(.06,.92,'R05 geometry retained · λ ≈ 1550 nm · schematic, not a fabricated device',fontsize=10,color='#506477')
fig.savefig(D/'r06_blueprint.pdf',bbox_inches='tight',pad_inches=.12);plt.close(fig)
