import json, numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle, Circle
from pathlib import Path
p=Path(__file__).parent; d=json.loads((p/'design_R8.json').read_text())
# Freeze logical geometry, not physical DRC. Same graph subsequently simulated.
fig=plt.figure(figsize=(8.27,11.69),facecolor='white'); gs=fig.add_gridspec(3,1,height_ratios=[2.5,1,1.15],hspace=.38,left=.09,right=.95,top=.91,bottom=.07)
fig.suptitle('R8 | SOI synthetic-flux quantum photonic demonstrator',fontsize=16,fontweight='bold',y=.97)
fig.text(.09,.935,'Design freeze • reciprocal pseudospin network • 1,550 nm • not a released mask',fontsize=9,color='#455a64')
a=fig.add_subplot(gs[0]); a.set_aspect('equal');a.axis('off');a.set_title('A. One rail — 36 site rings, 60 antiresonant link rings',loc='left',fontsize=11,fontweight='bold')
for y in range(6):
 for x in range(6):
  a.add_patch(FancyBboxPatch((2*x-.36,2*y-.36),.72,.72,boxstyle='round,pad=0,rounding_size=.19',fill=False,edgecolor='#174c77',lw=1.7))
  if x<5:
   a.add_patch(FancyBboxPatch((2*x+.6,2*y-.25),.8,.5,boxstyle='round,pad=0,rounding_size=.2',fill=False,edgecolor='#ca8030',lw=1.15))
   a.text(2*x+1,2*y+.34,f'{(y%4)}π/2',ha='center',fontsize=6,color='#855418')
  if y<5:a.add_patch(FancyBboxPatch((2*x-.25,2*y+.6),.5,.8,boxstyle='round,pad=0,rounding_size=.2',fill=False,edgecolor='#ca8030',lw=1.15))
a.annotate('bus 1',(-.37,0),(-2,0),arrowprops={'arrowstyle':'->','color':'#00897b'},va='center',fontsize=9)
a.annotate('bus 2',(12,0),(10.39,0),arrowprops={'arrowstyle':'->','color':'#00897b'},va='center',fontsize=9)
a.set(xlim=(-2.1,12.5),ylim=(-.8,10.9));a.text(0,-.65,'Blue: site rings   Orange: link rings   Labels: horizontal hop phase (one circulation)',fontsize=7.4)
b=fig.add_subplot(gs[1]);b.axis('off');b.set_title('B. Cross section and resonator design',loc='left',fontsize=11,fontweight='bold');b.set(xlim=(0,10),ylim=(0,3.2))
b.add_patch(Rectangle((.2,.15),4.6,2.65,fc='#e1edf2',ec='#607d8b'));b.add_patch(Rectangle((.2,.15),4.6,.35,fc='#afb9c1'));b.add_patch(Rectangle((1.1,1.2),.9,.42,fc='#174c77'));b.add_patch(Rectangle((2.65,1.2),.9,.42,fc='#174c77'));b.annotate('gap g',(2,1.85),(2.65,1.85),arrowprops={'arrowstyle':'<->'},ha='center',fontsize=8);b.text(.45,2.43,'SiO₂ cladding / 2 µm BOX',fontsize=8);b.text(.48,.69,'Si 480 × 220 nm; 3 gap candidates',fontsize=8);b.text(5.15,2.4,'R = 6 µm; m = 120; λg = λ0/neff',fontsize=8.5);b.text(5.15,1.7,'Lsite = mλg; Llink = (m + ½)λg',fontsize=8.5);b.text(5.15,1.0,'Upper/lower arcs: Llink/2 ± φ/β',fontsize=8.5);b.text(5.15,.3,'Actual coupling and length: MPB calibration',fontsize=8.1,color='#455a64')
c=fig.add_subplot(gs[2]);c.axis('off');c.set(xlim=(0,10),ylim=(0,4));c.set_title('C. Dual-rail logical channel and electrical trim',loc='left',fontsize=11,fontweight='bold')
for i,y in enumerate([3,2]):
 c.add_patch(Rectangle((1.2,y-.27),2.5,.54,fc='#e1edf2',ec='#174c77'));c.text(2.45,y,f'Ring array {i}',ha='center',va='center',fontsize=8);c.annotate('',(1.2,y),(.2,y),arrowprops={'arrowstyle':'->'});c.annotate('',(5,y),(3.7,y),arrowprops={'arrowstyle':'->'});c.text(5.08,y,'rail '+str(i)+' → detector / analyzer',va='center',fontsize=8)
c.add_patch(Rectangle((.2,.25),2.1,.85,fc='#f4f6f7',ec='#607d8b'));c.text(1.25,.68,'12-bit DAC\n3.3 V buffer',ha='center',va='center',fontsize=8);c.plot([2.3,3.2],[.68,.68],color='k');c.add_patch(Rectangle((3.2,.48),1.5,.4,fill=False));c.text(3.95,.68,'5 Ω + 500 Ω',ha='center',va='center',fontsize=7);c.annotate('',(5.4,.68),(4.7,.68),arrowprops={'arrowstyle':'->'});c.add_patch(Rectangle((5.4,.25),3.8,.85,fc='#fff3df',ec='#ca8030'));c.text(7.3,.68,'Thermal RC + phase trim\n156 channels / rail',ha='center',va='center',fontsize=8)
fig.text(.09,.03,'Figure R8.1 | Pre-simulation topology, dimensions and control architecture. Assumed material and thermal parameters; not PDK qualified.',fontsize=7.5,color='#455a64')
fig.savefig(p/'blueprint_R8.pdf');fig.savefig(p/'blueprint_R8.png',dpi=170);plt.close(fig)
