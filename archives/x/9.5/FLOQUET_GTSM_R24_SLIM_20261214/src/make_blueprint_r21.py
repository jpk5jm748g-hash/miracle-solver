"""Generate a deterministic logical blueprint. No hardware performance claim."""
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Circle
ROOT=Path(__file__).resolve().parent.parent
fig=plt.figure(figsize=(9.2,4.1),facecolor='white')
ax=fig.add_axes([.02,.08,.39,.84]); ax.set_xlim(-1.6,1.6); ax.set_ylim(-1.42,1.48); ax.set_aspect('equal'); ax.axis('off')
N=8; theta=np.pi/2-2*np.pi*np.arange(N)/N; xy=np.stack([np.cos(theta),np.sin(theta)],axis=1)
for i in range(N):
 x,y=xy[[i,(i+1)%N]].T; ax.plot(x,y,color=('#284c70' if i%2==0 else '#9b6b32'),lw=2.7,zorder=1)
for i in range(N//2):
 x,y=xy[[i,i+N//2]].T; ax.plot(x,y,'--',color='#9da4aa',lw=1.15,zorder=0)
for i,(x,y) in enumerate(xy):
 ax.add_patch(Circle((x,y),.153,facecolor='white',edgecolor='#203549',lw=1.6,zorder=3)); ax.text(x,y,str(i),ha='center',va='center',fontsize=10,zorder=4)
ax.text(0,1.36,'(a) Crossed-seam ring, unfolded',ha='center',fontsize=11,weight='bold'); ax.text(0,-1.27,'Solid: ZZ edges (two layers)\nDashed: optional channel SWAP pairs',ha='center',va='center',fontsize=9)
ax=fig.add_axes([.43,.10,.55,.82]); ax.set_xlim(0,7.5); ax.set_ylim(0,4); ax.axis('off')
ax.text(3.75,3.76,'(b) Palindromic step and exchange',ha='center',fontsize=11,weight='bold')
colors=['#e9edf2','#dce8f4','#f1e8d9','#e8edf1','#f1e8d9','#dce8f4','#e9edf2']; labs=['$R_z$','even\n$R_{zz}$','odd\n$R_{zz}$','$R_x$','odd\n$R_{zz}$','even\n$R_{zz}$','$R_z$']
for i,(c,l) in enumerate(zip(colors,labs)):
 x=.1+i*1.04; ax.add_patch(FancyBboxPatch((x,2.2),.92,.75,boxstyle='round,pad=0.02',facecolor=c,edgecolor='#34465a',lw=.85)); ax.text(x+.46,2.575,l,ha='center',va='center',fontsize=9)
ax.plot([.1,7.26],[1.97,1.97],color='#34465a',lw=.8); ax.plot([.1,.1],[1.97,2.05],color='#34465a'); ax.plot([7.26,7.26],[1.97,2.05],color='#34465a'); ax.text(3.68,1.70,'One substep $W(\\delta)$, repeat $r=T/\\delta$ times',ha='center',fontsize=9)
for x,w,txt in [(0.5,2.75,'$W(\\delta)^r$'),(4.1,1.30,'$M$'),(5.95,1.2,'Readout')]:
 ax.add_patch(FancyBboxPatch((x,.6),w,.60,boxstyle='round,pad=0.02',facecolor='#f7f8fa',edgecolor='#34465a',lw=.9)); ax.text(x+w/2,.90,txt,ha='center',va='center',fontsize=10)
ax.annotate('',xy=(4.05,.9),xytext=(3.3,.9),arrowprops={'arrowstyle':'->','lw':1.0}); ax.annotate('',xy=(5.90,.9),xytext=(5.45,.9),arrowprops={'arrowstyle':'->','lw':1.0}); ax.text(3.8,.27,'Ideal logical gates only; no pulse timing or loss estimate.',ha='center',fontsize=8,color='#4e565f')
fig.savefig(ROOT/'figures/r21_gate_blueprint.pdf',bbox_inches='tight'); plt.close(fig)
