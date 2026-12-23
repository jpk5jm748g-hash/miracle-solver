import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np
f,a=plt.subplots(figsize=(9,5.2),layout='constrained');a.set(xlim=(0,12),ylim=(-1.1,7.3));a.axis('off')
def wire(x,y,z,w):a.plot([x,z],[y,w],color='#243648',lw=1.8)
def resist(x,top,bottom,label):
    wire(x,top,x,top-.45); wire(x,bottom+.45,x,bottom)
    a.add_patch(Rectangle((x-.16,bottom+.45),.32,top-bottom-.9,edgecolor='#243648',facecolor='white',lw=1.5));a.text(x+.28,(top+bottom)/2,label,va='center',fontsize=9)
def cap(x,top,bottom,label):
    mid=(top+bottom)/2;wire(x,top,x,mid+.12);wire(x,bottom,x,mid-.12)
    wire(x-.28,mid+.12,x+.28,mid+.12);wire(x-.28,mid-.12,x+.28,mid-.12);a.text(x+.38,mid,label,va='center',fontsize=9)
def coil(x,top,bottom,label):
    wire(x,top,x,top-.35);wire(x,bottom+.35,x,bottom)
    for k in range(4):
        y=top-.35-k*(top-bottom-.7)/4;dy=(top-bottom-.7)/4;t=np.linspace(0,np.pi,30)
        a.plot(x+.22*np.sin(t),y-dy*t/np.pi,color='#243648',lw=1.6)
    a.text(x+.36,(top+bottom)/2,label,va='center',fontsize=9)
wire(.6,5.5,10.0,5.5);wire(.6,0,10.7,0)
cap(1,5.5,0,'C = 10 nF\nIC: 1 V');resist(3.1,5.5,0,'Rp = 6.4 kΩ');resist(5.1,5.5,2.9,'R1 = 12.5 Ω');coil(5.1,2.9,0,'L1 = 100 µH')
resist(7.5,5.5,2.9,'R2 = 62.1842 Ω');coil(7.5,2.9,0,'L2 = 11.40946 µH')
resist(10,5.5,2.9,'Rf = 500 Ω');cap(10,2.9,0,'Cp = 100 pF\nIC: 0 V')
for x in [1,3.1,5.1,7.5,10]:a.plot(x,5.5,'o',color='#243648',ms=4);a.plot(x,0,'o',color='#243648',ms=4)
a.plot(10,2.9,'o',color='#007c91');wire(10,2.9,11.1,2.9);a.text(11.1,3.12,'Vprobe',ha='center',color='#007c91',fontsize=10)
a.text(.6,6.0,'Node n: V(t)',color='#007c91',fontsize=11,fontweight='bold');a.text(.6,6.8,'R6 | Passive EP3 with a fourth readout state',fontsize=16,fontweight='bold',color='#243648');a.text(.6,-.55,'Ideal linear component targets; all R values are total effective values. No fabricated-device claim.',fontsize=10,color='#44546a');f.savefig('r6_readout_blueprint.pdf');plt.close(f)
