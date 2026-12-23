"""Generate the English mode/port engineering target diagram (not CAD)."""
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle, FancyArrowPatch
p=Path(__file__).resolve().parent
fig,ax=plt.subplots(figsize=(10.8,5.6)); ax.set_xlim(0,12);ax.set_ylim(0,6.5);ax.axis('off')
fig.patch.set_facecolor('white'); ax.text(.25,6.15,'FQE V9  |  Recoil gate and selective optical release',fontsize=17,fontweight='bold',color='#18304b')
ax.text(.25,5.75,'Coupled-mode / input-output engineering target — not a fabrication or full-wave drawing',fontsize=10,color='#49596a')
blue='#18304b'; green='#156d65'; orange='#b36126'; gray='#606b78'
def line(x1,y1,x2,y2,color=blue,ls='-',lw=1.8):ax.plot([x1,x2],[y1,y2],color=color,ls=ls,lw=lw)
def arr(a,b,color=green):ax.add_patch(FancyArrowPatch(a,b,arrowstyle='-|>',mutation_scale=13,color=color,lw=1.7))
for x,name in [(2,'A'),(5,'B'),(8,'C')]:
    ax.add_patch(Circle((x,4.45),.58,facecolor='#eef4f8',edgecolor=blue,lw=1.9));ax.text(x,4.45,name,ha='center',va='center',fontsize=16,color=blue,fontweight='bold')
line(2.58,4.45,4.42,4.45);line(5.58,4.45,7.42,4.45);ax.text(3.5,4.72,'v',ha='center',fontsize=12);ax.text(6.5,4.72,'w',ha='center',fontsize=12)
arr((.35,5.20),(3.0,5.20));ax.text(.4,5.38,'50 keV electron: Gaussian momentum packet',fontsize=9,color=green)
ax.text(2,3.65,'target weight 399/401',fontsize=9,ha='center',color=green,bbox=dict(facecolor='white',edgecolor='none',pad=1),zorder=5);ax.text(8,3.65,'target weight −40/401',fontsize=9,ha='center',color=green,bbox=dict(facecolor='white',edgecolor='none',pad=1),zorder=5)
line(1.75,3.95,1.75,2.78,green);line(1.75,2.78,4.8,2.78,green);line(8.25,3.95,8.25,2.78,green);line(8.25,2.78,5.6,2.78,green)
ax.add_patch(Rectangle((4.8,2.34),.8,.88,facecolor='#e7f3ed',edgecolor=green,lw=1.5));ax.text(5.2,2.78,'U',ha='center',va='center',fontsize=13,color=green,fontweight='bold');ax.text(7.25,3.06,'relative phase π',ha='center',fontsize=9,color=green)
arr((5.2,2.34),(5.2,1.79));ax.add_patch(Rectangle((4.35,1.22),1.7,.57,facecolor='#fff3df',edgecolor=orange,lw=1.5));ax.text(5.2,1.5,'Tunable port',ha='center',va='center',fontsize=10,color=orange)
arr((6.05,1.5),(8.5,1.5));ax.text(7.3,1.72,'one temporal mode',ha='center',fontsize=9,color=green)
ax.text(5.2,.91,'other orthogonal channels closed or included in loss budget',ha='center',fontsize=8,color=gray)
ax.text(9.0,4.97,'50 keV / 1 eV benchmark',fontsize=10,fontweight='bold',color=blue)
for k,t in enumerate(['Gate: 119 ns; 14.7 m nominal','Storage loss ≤ 132 s⁻¹','Internal Q ≥ 2.30×10¹³','Port on: 1.32×10⁸ s⁻¹','Port contrast ≥ 63.0 dB','Release: 75.8 ns (10 lifetimes)']):ax.text(9.0,4.58-k*.42,t,fontsize=9,color=gray)
ax.text(.25,.32,'Open obligations: common recoil harmonic, 3D fields, material dispersion/loss, beam guide, port bandwidth, switching work.',fontsize=9,color=gray)
fig.subplots_adjust(left=.02,right=.98,top=.98,bottom=.04);fig.savefig(p/'release_blueprint_v9.pdf');plt.close(fig)
