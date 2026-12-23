"""R07 functional schematic. Not a scaled fabrication mask."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Circle
p=Path(__file__).resolve().parent
fig,ax=plt.subplots(figsize=(10,5.1));ax.set(xlim=(0,12),ylim=(0,6));ax.axis('off')
blue='#245987';green='#16776d';purple='#735292';gray='#536273'
def block(x,y,w,h,c,t,s):
 ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.045,rounding_size=.10',fc='white',ec=c,lw=1.5));ax.text(x+w/2,y+h*.72,t,ha='center',va='center',fontsize=10,weight='bold',color=c);ax.text(x+w/2,y+h*.29,s,ha='center',va='center',fontsize=9)
def arr(x,y,X,Y,style='<->'):
 ax.add_patch(FancyArrowPatch((x,y),(X,Y),arrowstyle=style,mutation_scale=12,lw=1.4,color=gray))
ax.text(.2,5.73,'R07 | finite-correlation transducer & thermal anchor',fontsize=15,weight='bold',color='#253443')
block(.15,3.56,3.15,1.42,blue,'Microwave LC','5 GHz; L = 1.59 nH\nC = 637 fF; external port')
block(4.15,3.56,3.18,1.42,purple,'Piezoelastic mode','5 GHz; AlN reference\n1.140 μm thickness')
block(8.2,3.56,3.65,1.42,green,'Optical photonic molecule','1550 nm; 5 GHz doublet\nGₒ/2π = 1.5 MHz; pump')
arr(3.3,4.25,4.15,4.25);arr(7.33,4.25,8.2,4.25)
ax.text(3.72,4.47,'Gₑ',ha='center',fontsize=10);ax.text(7.76,4.47,'Gₒ',ha='center',fontsize=10)
for x,w,c in [(.15,3.15,blue),(4.15,3.18,purple),(8.2,3.65,green)]:
 block(x,1.66,w,1.2,c,'Auxiliary loss mode','λⱼ = √(kⱼ Bⱼ)/2\nMarkov damping Bⱼ')
 arr(x+w/2,3.56,x+w/2,2.86)
 ax.text(x+w/2,1.27,'independent bath',ha='center',fontsize=9,color=gray);arr(x+w/2,1.66,x+w/2,1.40,'->')
ax.text(.18,.66,'Thermal anchor: 20 mK sink; certify absorbed power, integrated G(T), and non-equilibrium occupation.',fontsize=10,color=gray)
ax.text(.18,.23,'Gaussian bath modes • T³ phase reference • Z₂ exchange of optical sites • solid-torus resonator candidate',fontsize=9,color=gray)
fig.savefig(p/'blueprint_r07.pdf',bbox_inches='tight');plt.close(fig)
