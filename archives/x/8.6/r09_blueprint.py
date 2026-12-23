"""Vector architecture drawing; all labels in English. Not a manufacturing mask."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyBboxPatch, FancyArrowPatch, Rectangle
import numpy as np
from pathlib import Path
root=Path(__file__).resolve().parent
fig=plt.figure(figsize=(10.6,7.4),facecolor='white'); ax=fig.add_axes([0,0,1,1]); ax.set(xlim=(0,10.6),ylim=(0,7.4)); ax.axis('off'); ax.set_aspect('equal')
ink='#172b43'; blue='#235b83'; teal='#167c80'; gold='#b27b2b'; grey='#546575'; light='#eaf2f5'; red='#a03e51'
def txt(x,y,s,fs=10,**kw): ax.text(x,y,s,fontsize=fs,color=kw.pop('color',ink),ha=kw.pop('ha','left'),va=kw.pop('va','center'),**kw)
def box(x,y,w,h,title,sub=None,fc='white',ec=blue):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.025,rounding_size=0.08',fc=fc,ec=ec,lw=1.2))
    txt(x+w/2,y+h*(.64 if sub else .5),title,11,ha='center',fontweight='bold')
    if sub: txt(x+w/2,y+h*.28,sub,9,ha='center',color=grey)
def arr(a,b,col=blue,style='-|>',lw=1.3): ax.add_patch(FancyArrowPatch(a,b,arrowstyle=style,mutation_scale=12,lw=lw,color=col))
txt(.35,7.05,'R09  |  DISTRIBUTED COOPERATIVE SPIN MEMORY',17,fontweight='bold')
txt(.35,6.73,'Reciprocal 32-cell optical loop   •   finite-delay network design   •   1537.8 nm proxy',10.4,color=grey)
ax.plot([.35,10.25],[6.5,6.5],color=blue,lw=1.3)
# Left: physical loop topology
cx,cy,R=2.55,4.29,1.38
ax.add_patch(Circle((cx,cy),R,fill=False,ec=blue,lw=9,alpha=.18)); ax.add_patch(Circle((cx,cy),R,fill=False,ec=blue,lw=1.5))
for j in range(32):
    t=2*np.pi*j/32
    p=np.array([cx,cy])+R*np.array([np.cos(t),np.sin(t)])
    q=np.array([cx,cy])+(R+.22)*np.array([np.cos(t),np.sin(t)])
    ax.plot([p[0],q[0]],[p[1],q[1]],color=grey,lw=.9)
    ax.add_patch(Circle(p,.057,fc=teal if j%2==0 else red,ec='white',lw=.4,zorder=4));ax.add_patch(Circle(q,.025,fc=gold,ec='none'))
txt(cx,cy+.35,'SOLID TORUS',12,ha='center',fontweight='bold')
txt(cx,cy+.03,'32 identical cells',10.3,ha='center')
txt(cx,cy-.27,'R = 8.469 µm',10.3,ha='center')
txt(cx,cy-.56,'m = 96 | $n_g$ = 4 target',9,ha='center',color=grey)
# guide callouts
arr((.45,5.95),(1.48,5.25),teal); txt(.4,6.07,'Gaussian source regularization',10,color=teal)
arr((3.77,5.95),(3.55,5.31),grey);txt(3.9,6.05,'T³ Fourier cells',10,ha='right',color=grey)
ax.add_patch(Circle((.55,2.51),.066,fc=teal,ec='none'));txt(.68,2.51,'even control phase',9.2)
ax.add_patch(Circle((2.4,2.51),.066,fc=red,ec='none'));txt(2.53,2.51,'odd phase (Möbius)',9.2)
txt(.53,2.25,'Gold markers: identical useful taps; both directions',8.8,color=grey)
# right: reduction
box(5.03,5.24,2.13,.82,'Symmetric combiner','64 directional taps',fc=light)
box(7.94,5.24,2.2,.82,'External port','matched write / read',fc=light)
arr((4.18,4.9),(5.03,5.53));arr((7.16,5.65),(7.94,5.65),style='<|-|>');txt(7.55,5.95,'r, delay',8.5,ha='center')
box(5.03,3.98,2.13,.8,'Optical bright B','g / 2π = 56.04 MHz',fc='white')
arr((6.1,5.24),(6.1,4.78),style='<|-|>')
box(7.94,3.98,2.2,.8,'Discarded branch','h / 2π = 1.121 MHz',ec=gold)
arr((7.16,4.38),(7.94,4.38),gold)
box(5.03,2.69,2.13,.8,'Alternating spin S','V = diag(±1)',fc=light,ec=teal)
arr((6.1,3.98),(6.1,3.49),teal,style='<|-|>');txt(6.21,3.74,'Ω(t)',10,color=teal)
box(7.94,2.69,2.2,.8,'Coherent controller','calibrate / gate / isolate',ec=teal)
arr((7.94,3.08),(7.16,3.08),teal)
# bottom spec strip
ax.plot([.35,10.25],[1.95,1.95],color=blue,lw=1.1)
for x,t,s in [(0.4,'PORT TARGET','Qᵢ = 1.739 × 10⁷\nκₑ/2π = 11.21 GHz'),(3.13,'CELL TARGET','22.1875 fs delay\n0.15613% useful tap'),(5.72,'CONTROL SCHEDULE','14.20 µs write/read\n71 µs isolated hold'),(8.18,'NETWORK CERTIFICATE','99.41418% cycle\n99.20418% with extra error')]:
    txt(x,1.65,t,9.2,fontweight='bold',color=blue);txt(x,1.12,s,10,va='center',linespacing=1.45)
txt(.4,.48,'Architecture specification only. Phase/group indices, polarization, Maxwell scattering, emitter placement and switches require validation.',8.6,color=grey)
txt(.4,.24,'All efficiencies refer to the declared passive scalar network; not measured Er:Si performance.',8.6,color=grey)
fig.savefig(root/'r09_blueprint.pdf',bbox_inches=None,pad_inches=0);plt.close(fig)
