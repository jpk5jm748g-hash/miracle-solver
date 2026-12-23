"""Blueprint of the explicitly matched passive load, before verification."""
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch, Circle
fig,ax=plt.subplots(figsize=(10,4.2)); ax.set_xlim(-.6,12); ax.set_ylim(-.2,5.4); ax.axis('off')
wire='#18334c'; blue='#137c8b'; gray='#475569'
def line(x,y,x2,y2,c=wire,lw=1.6):ax.plot([x,x2],[y,y2],color=c,lw=lw)
def txt(x,y,s,**kw): ax.text(x,y,s,ha='center',va='center',fontsize=10,color=kw.pop('color',wire),bbox=dict(facecolor='white',edgecolor='none',pad=1),**kw)
def resistor(x,y):
    line(x,y,x,y-.28);ax.add_patch(Rectangle((x-.13,y-.83),.26,.55,fill=False,ec=wire,lw=1.5));line(x,y-.83,x,1)
def cap(x,y,c=wire):
    line(x,y,x,y-.49,c);line(x-.17,y-.49,x+.17,y-.49,c);line(x-.17,y-.62,x+.17,y-.62,c);line(x,y-.62,x,1,c)
for i,x in enumerate([1,4.1,7.2]):
    line(x,3.5,x+1.8,3.5);line(x,1,x+1.8,1)
    line(x,3.5,x,2.72);ax.add_patch(Rectangle((x-.15,2.42),.3,.3,fill=False,ec=wire,lw=1.4));line(x-.1,2.47,x+.1,2.67);line(x-.1,2.67,x+.1,2.47);line(x,2.42,x,1)
    resistor(x+.85,3.5);cap(x+1.7,3.5)
    txt(x,1.65,'JJ'+str(i+1));txt(x+.85,1.65,'R' if i<2 else 'Rint');txt(x+1.7,1.65,'C' if i<2 else 'Cint')
    txt(x+.9,.53,'node '+str(i+1));txt(x+.9,4.46,'Ib'+(' + data trigger' if i==0 else ''))
    ax.add_patch(FancyArrowPatch((x+.9,4.2),(x+.9,3.55),arrowstyle='-|>',mutation_scale=12,color=wire,lw=1.4))
    ax.plot(x+.9,3.5,'o',color=wire,ms=4)
for x in [2.8,5.9]:
    line(x,3.5,x+.15,3.5);import numpy as np
    t=np.linspace(0,3*np.pi,100); ax.plot(x+.15+1.*t/(3*np.pi),3.5+.15*np.abs(np.sin(t)),color=wire,lw=1.5);line(x+1.15,3.5,x+1.3,3.5);txt(x+.65,3.92,'L')
line(9,3.5,11.1,3.5,blue);line(9,1,11.1,1,blue)
ax.add_patch(Rectangle((9.3,.78),2.15,3,fill=False,ls='--',ec=blue,lw=1.3));resistor(9.8,3.5);cap(10.9,3.5,blue);txt(9.8,1.65,'RL',color=blue);txt(10.9,1.65,'CL',color=blue);txt(10.4,4.08,'Matched passive load',color=blue)
line(10.9,3.5,11.65,3.5,blue);ax.add_patch(FancyArrowPatch((11.65,3.5),(11.65,4.9),arrowstyle='-|>',mutation_scale=12,color=blue));txt(10.7,5.05,'Ideal voltage integrator',color=blue)
line(.25,1,11.1,1);txt(.2,.52,'Ground');line(.25,1,.25,.8);line(.1,.8,.4,.8);line(.15,.7,.35,.7)
fig.text(.5,.015,'R07 circuit blueprint: shunt and capacitor partition at node 3; every resistor at the same bath temperature.',ha='center',fontsize=9,color=gray)
fig.savefig(Path(__file__).resolve().parents[1]/'figures'/'matched_load_r07.pdf',bbox_inches='tight');plt.close(fig)
