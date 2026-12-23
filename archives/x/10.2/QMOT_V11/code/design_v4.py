"""Schematic only, not a fabrication mask or full-wave simulation."""
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle, FancyArrowPatch
p=Path(__file__).resolve().parents[1]/'figures'
fig=plt.figure(figsize=(7,6.2)); ax=fig.add_axes([.08,.52,.84,.40]); ax.set_aspect('equal'); ax.axis('off'); ax.set_xlim(-3.3,3.3);ax.set_ylim(-1.65,1.55)
for x,lab in [(-1.12,'L'),(1.12,'R')]:
    ax.add_patch(Circle((x,0),1.02,fill=False,lw=5,ec='#25768c'))
    ax.add_patch(Circle((x,0),.93,fill=False,lw=1.2,ec='#333333'))
    ax.text(x,0,lab,ha='center',va='center',fontsize=14)
    ax.text(x,-1.29,'$+E_z$' if x<0 else '$-E_z$',ha='center',fontsize=11)
ax.annotate('optical coupling',xy=(0,.18),xytext=(0,1.33),ha='center',arrowprops=dict(arrowstyle='->',lw=1),fontsize=10)
ax.text(-3.25,1.35,'A',weight='bold',fontsize=12);ax.text(0,-1.57,'Two annular optical sites; differential electrode polarity',ha='center',fontsize=10)
b=fig.add_axes([.08,.09,.84,.37]);b.axis('off');b.set_xlim(0,10);b.set_ylim(0,4)
b.text(.03,3.78,'B',weight='bold',fontsize=12)
for x,sg in [(1,1),(6,-1)]:
    b.add_patch(Rectangle((x,1.35),3,.95,fc='#dce8ec',ec='#25768c'))
    b.add_patch(Rectangle((x,2.30),3,.13,fc='#656565'))
    b.add_patch(Rectangle((x,1.22),3,.13,fc='#656565'))
    b.add_patch(FancyArrowPatch((x+1.5,1.47 if sg==1 else 2.18),(x+1.5,2.18 if sg==1 else 1.47),arrowstyle='-|>',mutation_scale=12,lw=1.5,color='#444444'))
    b.text(x+1.5,2.7,'top electrode '+('−' if sg==1 else '+'),ha='center',fontsize=10)
    b.text(x+1.5,.93,'bottom electrode '+('+' if sg==1 else '−'),ha='center',fontsize=10)
    b.plot([x,x+3],[3.17,3.17],color='#333');b.plot([x,x],[3.07,3.27],color='#333');b.plot([x+3,x+3],[3.07,3.27],color='#333');b.text(x+1.5,3.29,'$w=0.5$ μm',ha='center',fontsize=9)
b.text(5,1.8,'$d=0.6$ μm',ha='center',fontsize=9)
b.text(5,.37,'$R=30$ μm per ring; 5-GHz lumped LC target\nIdeal insulating lateral boundaries; not to scale',ha='center',fontsize=10)
fig.savefig(p/'differential_annulus_v4.pdf',bbox_inches='tight');fig.savefig(p/'differential_annulus_v4.svg',bbox_inches='tight');plt.close(fig)
