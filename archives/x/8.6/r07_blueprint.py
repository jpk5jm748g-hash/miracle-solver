"""Vector schematic of the ideal R07 angular interface; not an optical fabrication drawing."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Wedge, FancyBboxPatch, Arc
D=Path(__file__).resolve().parent
fig=plt.figure(figsize=(11,7.1),facecolor='white')
fig.text(.055,.955,'R07  |  Near-complete collection and collective-state control',fontsize=17,fontweight='bold',color='#20394a')
fig.text(.055,.913,'Same N = 32 ring / Au solid torus · 0.8 eV carrier · ideal matched angular port',fontsize=11,color='#526575')
ax=fig.add_axes([.055,.34,.43,.51]);ax.set_aspect('equal');ax.set_xlim(-1.6,1.6);ax.set_ylim(-1.65,1.65);ax.axis('off')
ax.add_patch(Circle((0,0),.30,fc='#ba963d',ec='#97762d'));ax.add_patch(Circle((0,0),.20,fc='white',ec='#97762d'))
phi=np.arange(32)*2*np.pi/32
ax.scatter(1.25*np.cos(phi),1.25*np.sin(phi),s=33,c=np.where(np.arange(32)%2==0,'#245f93','#b3433b'),zorder=3)
ax.plot([0,1.25],[0,0],ls='--',color='#526575',lw=1);ax.text(.75,.1,'308.3 nm',fontsize=9,ha='center')
ax.annotate('Au: 61.7 / 12.3 nm\nmajor / minor radius',xy=(.22,.20),xytext=(-.62,.66),fontsize=9,arrowprops=dict(arrowstyle='->',color='#97762d'),color='#715a22')
ax.set_title('A  |  Active region — top view',loc='left',fontsize=12,fontweight='bold')
ax.text(0,-1.53,'Alternating sign = storage mode; uniform sign = readout',fontsize=8.7,ha='center')
ax=fig.add_axes([.53,.34,.42,.51]);ax.set_aspect('equal');ax.set_xlim(-1.7,1.7);ax.set_ylim(-1.65,1.65);ax.axis('off')
ang=np.degrees(np.arccos(.99));rad=1.38
# Cross-section of accepted sphere: two large side arcs, openings around +z and -z.
for start,end in [(-90+ang,90-ang),(90+ang,270-ang)]:
    ax.add_patch(Wedge((0,0),rad,start,end,width=.11,fc='#7aa8be',ec='#42788e',lw=1))
for s in (-1,1):
    ax.plot([0,s*rad*np.sin(np.radians(ang))],[0,rad*.99],ls='--',color='#8b7260',lw=.8)
    ax.plot([0,s*rad*np.sin(np.radians(ang))],[0,-rad*.99],ls='--',color='#8b7260',lw=.8)
ax.plot([-1.25,1.25],[0,0],color='#93a1ab',lw=.8)
for x in (-1.25,1.25):ax.scatter(x,0,s=48,c='#245f93',zorder=5)
for x in (-.25,.25):ax.add_patch(Circle((x,0),.05,fc='#ba963d',ec='#97762d'))
ax.annotate('8.11° polar\nclearance',xy=(.17,1.25),xytext=(.6,1.43),fontsize=9,arrowprops=dict(arrowstyle='->',color='#8b7260'))
ax.text(0,.68,'99% solid angle\naccepted (ideal)',ha='center',fontsize=11,fontweight='bold',color='#315b70')
ax.annotate('Matched field\n→ coherent combiner',xy=(1.38,0),xytext=(.55,-.68),fontsize=9,ha='center',arrowprops=dict(arrowstyle='->',color='#42788e'))
ax.set_title('B  |  Collector — meridional section',loc='left',fontsize=12,fontweight='bold')
ax.text(0,-1.53,'Angular aperture only; optical back-action not solved',fontsize=8.7,ha='center')
ax=fig.add_axes([.055,.072,.89,.215]);ax.axis('off');ax.set_xlim(0,1);ax.set_ylim(0,1)
labels=[('WRITE','1 / Γ₀'),('SWAP','π / (2g)'),('STORE','1000 / Γ₀'),('SWAP','π / (2g)'),('READ','1 / Γ₀')]
for i,(h,t) in enumerate(labels):
    x=.005+.20*i
    ax.add_patch(FancyBboxPatch((x,.43),.18,.43,boxstyle='round,pad=.006',fc='#e7eef2' if i!=2 else '#e3eee6',ec='#6c8795',lw=.9))
    ax.text(x+.09,.71,h,ha='center',fontsize=10,fontweight='bold',color='#263f4c');ax.text(x+.09,.53,t,ha='center',fontsize=9)
    if i<4:ax.annotate('',xy=(x+.199,.645),xytext=(x+.186,.645),arrowprops=dict(arrowstyle='->',color='#6c8795',lw=1))
ax.text(.005,.23,'g = 10⁴ Γ₀    ·    additional uniform loss ≤ 10⁻⁶ Γ₀    ·    ideal 99% belt cycle > 99.0328%',fontsize=10,fontweight='bold',color='#315b70')
ax.text(.005,.02,'Requirements, not physical component ratings. Absolute timing needs a specified emitter dipole, lifetime, and calibrated drive.',fontsize=9,color='#526575')
fig.savefig(D/'r07_blueprint.pdf',bbox_inches='tight',pad_inches=.13);plt.close(fig)
