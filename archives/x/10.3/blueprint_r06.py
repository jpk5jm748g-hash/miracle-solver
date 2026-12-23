"""Vector system blueprint; schematic dimensions are design targets, not CAD."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Circle, Rectangle, FancyArrowPatch
p=Path(__file__).resolve().parent
fig,ax=plt.subplots(figsize=(9,4.7)); ax.set_xlim(0,10);ax.set_ylim(0,5.2);ax.axis('off')
blue='#245987'; green='#16776d'; purple='#735292'; gray='#536273'
def block(x,y,w,h,c,title,sub):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.045,rounding_size=0.10',facecolor='white',edgecolor=c,lw=1.6));ax.text(x+w/2,y+h*.70,title,ha='center',va='center',fontsize=11,weight='bold',color=c);ax.text(x+w/2,y+h*.31,sub,ha='center',va='center',fontsize=9)
def arrow(x,y,X,Y,c=gray,style='<->'):
    ax.add_patch(FancyArrowPatch((x,y),(X,Y),arrowstyle=style,mutation_scale=13,lw=1.4,color=c))
ax.text(.2,4.98,'R06 | bidirectional finite-pulse interface',weight='bold',fontsize=15,color='#253443')
block(.2,2.9,2.15,1.45,blue,'Microwave LC','5 GHz • 50 Ω\nL = 1.59 nH; C = 637 fF')
block(3.02,2.9,2.0,1.45,purple,'AlN reference plate','5 GHz thickness mode\nt = 1.140 μm; A = 1 μm²')
block(5.7,2.9,4.08,1.45,green,'Photonic molecule','1550 nm • 5 GHz doublet\nJ/2π = 2.5 GHz; g₃/2π ≥ 100 kHz')
arrow(2.35,3.65,3.02,3.65);arrow(5.02,3.65,5.7,3.65)
ax.text(2.68,3.84,'Gₑ',ha='center',fontsize=10);ax.text(5.36,3.84,'Gₒ',ha='center',fontsize=10)
# Ring symbols are in separate lower zone; not scaled geometry.
for x in [6.6,8.2]:ax.add_patch(Circle((x,2.07),.37,fill=False,lw=4,ec=green))
ax.plot([6.98,7.82],[2.07,2.07],ls='--',color=green,lw=1.5);ax.text(7.4,2.23,'J',ha='center',fontsize=10)
ax.plot([5.95,8.85],[1.5,1.5],lw=2,color=green);ax.text(8.93,1.50,'signal bus',va='center',fontsize=9);arrow(7.4,1.12,7.4,1.48,green,'->');ax.text(7.4,.91,'resonant pump',ha='center',fontsize=9)
block(.2,.80,2.15,1.48,blue,'Temporal mode','sin² envelope\nidentical 2 ms I/O gates')
block(3.02,.80,2.0,1.48,purple,'Thermal link','20 mK bath\nPabs ≤ ∫ G(T) dT')
arrow(1.28,2.28,1.28,2.9,blue);arrow(4.02,2.28,4.02,2.9,purple)
ax.text(.2,.27,'Functional blueprint only. Reference plate dimensions, lumped rates and optical targets are not a validated common geometry.',fontsize=9,color=gray)
fig.savefig(p/'blueprint_r06.pdf',bbox_inches='tight');plt.close(fig)
