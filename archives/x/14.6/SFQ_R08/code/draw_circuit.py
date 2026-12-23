from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import Circle,Rectangle
import numpy as np
root=Path(__file__).resolve().parents[1]
fig,ax=plt.subplots(figsize=(9.0,4.1));ax.set_aspect('equal');ax.axis('off')
def wire(x,y,**kw):ax.plot(x,y,color='#24354a',lw=1.3,solid_capstyle='round',**kw)
def junction(x,y):
 ax.add_patch(Rectangle((x-.15,y-.15),.3,.3,fill=False,ec='#24354a',lw=1.3));wire([x-.1,x+.1],[y-.1,y+.1]);wire([x-.1,x+.1],[y+.1,y-.1])
def res(x):
 wire([x,x],[2.6,1.9]);ys=np.linspace(1.9,1.1,9);xs=[x]+[x+(-1)**j*.095 for j in range(1,8)]+[x];wire(xs,ys);wire([x,x],[1.1,.3])
def cap(x):
 wire([x,x],[2.6,1.6]);wire([x-.15,x+.15],[1.6,1.6]);wire([x-.15,x+.15],[1.4,1.4]);wire([x,x],[1.4,.3])
def source(x,label):
 wire([x,x],[2.6,1.82]);ax.add_patch(Circle((x,1.5),.32,fill=False,ec='#24354a',lw=1.3));ax.annotate('',(x,1.70),(x,1.30),arrowprops={'arrowstyle':'->','color':'#24354a','lw':1.3});wire([x,x],[1.18,.3]);ax.text(x-.35,1.5,label,ha='right',va='center',fontsize=9)
for j,x in enumerate([0,3.5,7]):
 wire([x-.55,x+1.2],[2.6,2.6]);wire([x-.55,x+1.2],[.3,.3]);source(x-.55,r'$I_b$');wire([x,x],[2.6,1.65]);junction(x,1.5);wire([x,x],[1.35,.3]);res(x+.6);cap(x+1.2)
 ax.text(x,1.08,f'J{j+1}',ha='center',fontsize=9);ax.text(x+.6,.87,'R',ha='center',fontsize=9);ax.text(x+1.2,.87,'C',ha='center',fontsize=9);ax.plot(x,2.6,'o',ms=4,color='#24354a');ax.text(x,2.86,f'$V_{j+1}$',ha='center',fontsize=10)
 for dx in [-.55,0,.6,1.2]: ax.plot(x+dx,.3,'o',ms=2.5,color='#24354a')
for x in [0,3.5]:
 start=x+1.2;end=x+2.95;mid=(start+end)/2;wire([start,mid-.5],[2.6,2.6]);tt=np.linspace(0,np.pi,40)
 for i in range(4):wire(mid-.5+i*.25+.125*(1-np.cos(tt)),2.6+.15*np.sin(tt))
 wire([mid+.5,end],[2.6,2.6]);ax.text(mid,2.95,'L',ha='center',fontsize=10)
wire([-2,8.2],[.3,.3]);wire([-2,-.55],[2.6,2.6]);source(-2,r'$I_{trig}$');wire([3.5,3.5],[.3,.06]);wire([3.25,3.75],[.06,.06]);wire([3.33,3.67],[-.06,-.06]);wire([3.43,3.57],[-.18,-.18]);ax.set_xlim(-3.2,8.65);ax.set_ylim(-.4,3.45);fig.tight_layout();fig.savefig(root/'figures'/'jtl_schematic.pdf',bbox_inches='tight');fig.savefig(root/'figures'/'jtl_schematic.svg',bbox_inches='tight');plt.close(fig)
