from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Circle
import numpy as np,csv
p=Path(__file__).parent
rows=list(csv.DictReader((p/'gate_weights_v7.csv').open()))
fig,ax=plt.subplots(figsize=(12,6.5)); ax.set_xlim(-.2,12);ax.set_ylim(-.1,6.6);ax.axis('off');
fig.patch.set_facecolor('white');ax.text(.1,6.35,'V15 | Joint gate + DC load / finite-band contact realization',size=16,weight='bold');ax.text(.1,6.03,'Two identical contact-assigned layers, 48 sites × 2 orbitals. Model-level schematic, not fabrication dimensions.',size=9,color='#475569')
colors=['#d97706','#64748b','#0f766e','#2563eb']
for i,r in enumerate(rows):
 x,y,z=[int(r[k]) for k in ['x','y','z']];
 if z:continue
 lab=0 if x*x+y*y==1 else 1 if max(abs(x),abs(y))==2 else 2 if x>0 else 3
 xx=.9+(x+2)*.59;yy=1.7+(y+2)*.59
 ax.add_patch(FancyBboxPatch((xx-.25,yy-.25),.5,.5,boxstyle='round,pad=0.02',facecolor=colors[lab],edgecolor='white'))
 ax.text(xx,yy+.05,str(lab),color='white',size=10,ha='center',weight='bold');ax.text(xx,yy-.13,'G'+r['gate_terminal'],color='white',size=6.5,ha='center')
ax.text(.8,4.5,'One of two layers',weight='bold',size=11);ax.text(.8,1.05,'Each site: two orbitals; gate to drive G0 or G1',size=8)
for i,name in enumerate(['0  Inner drive','1  Outer drive','2  Probe (+)','3  Probe (−)']):
 ax.add_patch(Circle((.9+i*.85,.63),.08,color=colors[i]));ax.text(.9+i*.85,.43,name.split()[0],ha='center',size=8)
ax.text(.72,.1,'Terminal index = block label',size=8,color='#475569')
# Center device/lead zoom
ax.add_patch(FancyBboxPatch((4.2,2.1),1.45,1.15,boxstyle='round,pad=0.08',facecolor='#e2e8f0',edgecolor='#475569'))
ax.text(4.93,2.92,'Device orbital',ha='center',size=10,weight='bold');ax.text(4.93,2.53,'onsite + gate',ha='center',size=9)
for i in range(4):
 xx=6.3+i*.53;ax.add_patch(Circle((xx,2.68),.13,facecolor='#ffffff',edgecolor='#334155',linewidth=1.8))
 if i:ax.plot([xx-.53+.13,xx-.13],[2.68,2.68],color='#334155',lw=1.5)
ax.plot([5.73,6.17],[2.68,2.68],color='#334155',lw=1.8);ax.text(5.95,2.99,r'$\sqrt{B}$',ha='center',size=10);ax.text(6.56,2.99,r'$B$',ha='center',size=10);ax.text(8.2,2.67,'⋯',size=17);ax.text(6.3,2.19,'Semi-infinite chain, onsite μ',size=9);ax.text(4.17,3.6,'96 independent microscopic lead channels',size=10,weight='bold');ax.text(4.17,3.35,'Grouped by the four contact labels',size=9,color='#475569')
# load
ax.add_patch(FancyBboxPatch((9.0,2.05),2.65,2.25,boxstyle='round,pad=0.08',facecolor='#f8fafc',edgecolor='#64748b'))
ax.text(10.325,4.05,'DC readout',ha='center',size=11,weight='bold');ax.plot([9.35,9.95],[3.45,3.45],color=colors[2],lw=2);ax.plot([10.75,11.28],[3.45,3.45],color=colors[3],lw=2)
ax.text(9.38,3.65,'2',size=9);ax.text(11.23,3.65,'3',size=9)
xx=np.linspace(9.95,10.75,9);yy=np.array([0,.12,-.12,.12,-.12,.12,-.12,.12,0])+3.45;ax.plot(xx,yy,color='#334155',lw=1.5)
ax.text(10.35,3.11,'R ≈ 89.875 kΩ',ha='center',size=10,weight='bold');ax.text(10.35,2.7,'Ideal AC bypass',ha='center',size=9);ax.text(10.35,2.4,'Fixed DC probe voltages',ha='center',size=8)
ax.text(4.2,1.25,'Drive: terminal potentials ±0.5 mV; differential ±1 mV',size=9);ax.text(4.2,.91,'Finite-band verification: B = 10, 100, 1000 in energy units t₀',size=9);ax.text(4.2,.57,'Wide-band joint optimum applies to the specified drive-only gate class.',size=9,color='#475569')
ax.text(4.2,.25,'No material fit, fabrication tolerances or RF/thermal specification.',size=9,color='#475569')
fig.savefig(p/'fig_blueprint_v15.png',dpi=170,bbox_inches='tight');fig.savefig(p/'fig_blueprint_v15.svg',bbox_inches='tight');plt.close(fig)
