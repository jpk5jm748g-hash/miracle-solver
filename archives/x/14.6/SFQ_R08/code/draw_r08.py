"""Vector lumped schematic of the R08 receiver and ideal two-pulse meter interface."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle,Circle,FancyArrowPatch
root=Path(__file__).resolve().parents[1];fig,ax=plt.subplots(figsize=(10,5.5));ax.set_xlim(0,10);ax.set_ylim(0,6);ax.axis('off');ink='#17324d';accent='#0d766e'
def line(x,y,X,Y,**kw):ax.plot([x,X],[y,Y],color=ink,lw=1.3,**kw)
def text(x,y,s,**kw):ax.text(x,y,s,fontsize=9,color=ink,**kw)
text(.2,5.78,'R08 | Four nonlinear Josephson junctions with reciprocal loading',fontsize=15) if False else ax.text(.2,5.78,'R08  |  Four nonlinear Josephson junctions',fontsize=16,fontweight='bold',color=ink)
text(.2,5.45,'Lumped-model blueprint • not a fabrication layout • all branch values below include total effective C and R')
xs=[1.15,3.3,5.45,7.6];y=3.85;ground=1.65
for i,x in enumerate(xs):
 line(x-.55,y,x+.65,y);ax.add_patch(Circle((x,y),.045,color=ink));line(x,4.72,x,y+.08);ax.add_patch(FancyArrowPatch((x,4.65),(x,4.0),arrowstyle='-|>',mutation_scale=11,color=ink));text(x,4.88,f'$I_{{b{i+1}}}$',ha='center')
 for dx in [-.55,0,.65]:line(x+dx,y,x+dx,3.25);line(x+dx,2.65,x+dx,ground)
 # Shunt resistor
 xx=x-.55;zz=np.linspace(3.25,2.65,9);xxs=xx+np.array([0,-.1,.1,-.1,.1,-.1,.1,-.1,0]);ax.plot(xxs,zz,color=ink,lw=1.3);text(xx-.13,2.95,'R',ha='right')
 # JJ cross
 ax.add_patch(Rectangle((x-.12,2.80),.24,.3,edgecolor=ink,facecolor='white',lw=1.3));line(x,3.25,x,3.10);line(x,2.80,x,2.65);line(x-.09,2.82,x+.09,3.08);line(x-.09,3.08,x+.09,2.82);text(x,2.38,f'JJ{i+1}',ha='center',fontweight='bold')
 # capacitor
 xx=x+.65;line(xx,3.25,xx,3.01);line(xx-.13,3.01,xx+.13,3.01);line(xx-.13,2.89,xx+.13,2.89);line(xx,2.89,xx,2.65);text(xx+.18,2.95,'C',ha='left')
 line(x-.55,ground,x+.65,ground);line(x,ground,x,1.48);line(x-.16,1.48,x+.16,1.48);line(x-.105,1.4,x+.105,1.4);line(x-.05,1.33,x+.05,1.33)
 if i<3:
  x0=x+.65;x1=xs[i+1]-.55;t=np.linspace(0,1,160);ax.plot(x0+(x1-x0)*t,y+.14*np.abs(np.sin(4*np.pi*t)),color=ink,lw=1.4);text((x0+x1)/2,y+.28,f'$L_{{{i+1}{i+2}}}$',ha='center')
ax.add_patch(FancyArrowPatch((.15,4.15),(xs[0]-.55,3.85),arrowstyle='-|>',mutation_scale=13,color=accent,lw=1.6));ax.text(.12,4.4,'Data current',fontsize=9,color=accent)
ax.add_patch(Rectangle((6.92,1.17),1.52,3.88,fill=False,edgecolor=accent,lw=1.4,ls='--'));ax.text(7.68,1.04,'Nonlinear receiver',ha='center',fontsize=9,color=accent,fontweight='bold')
ax.add_patch(FancyArrowPatch((8.27,3.85),(9.0,3.85),arrowstyle='-|>',mutation_scale=12,color=accent,lw=1.4,linestyle='--'));ax.add_patch(Rectangle((8.95,3.23),.92,1.23,edgecolor=accent,facecolor='#ecf8f4',lw=1.3));ax.text(9.41,3.88,'Ideal LC\necho meter',ha='center',va='center',fontsize=9,color=accent);ax.text(9.41,3.1,'two impulses',ha='center',va='top',fontsize=8,color=accent)
text(.2,.76,'Each JJ:  $I_c$ = 1.7 mA,   $R$ = 0.0405706 Ω,   $C$ = 58.8077 pF,   $L$ = 0.0645306 pH.');text(.2,.48,'Bias: 23.8 µA per node.  Bit 1: +93.5 mA for 2.29 ps at node 1.  Period: 95.435 ps.');text(.2,.20,'Meter model: 104.784 GHz, 34.482 fF, 66.905 pH.  Coupling switches and physical readout chain are not designed.');fig.subplots_adjust(left=.01,right=.99,top=.99,bottom=.01);fig.savefig(root/'figures'/'receiver_meter_r08.pdf');plt.close(fig)
