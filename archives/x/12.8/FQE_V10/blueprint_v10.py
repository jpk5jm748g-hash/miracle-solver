"""Editable reduced-mode architecture diagram, not material CAD."""
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyBboxPatch, FancyArrowPatch
p=Path(__file__).resolve().parent
fig,ax=plt.subplots(figsize=(12,6.4));fig.patch.set_facecolor('white');ax.set(xlim=(0,12),ylim=(0,6.4));ax.axis('off')
navy='#18304b';teal='#116a65';gray='#526173';light='#eaf2f6';amber='#a75b25'
def text(x,y,s,**kw):ax.text(x,y,s,color=kw.pop('color',navy),fontsize=kw.pop('fontsize',10),**kw)
def arr(a,b,col=navy,style='-|>'):ax.add_patch(FancyArrowPatch(a,b,arrowstyle=style,mutation_scale=13,color=col,lw=1.6))
def block(x,y,w,h,title,sub):
 ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.04,rounding_size=0.07',edgecolor=navy,facecolor=light,lw=1.4));text(x+w/2,y+h*.64,title,ha='center',fontweight='bold',fontsize=11);text(x+w/2,y+h*.26,sub,ha='center',fontsize=9,color=gray)
text(.25,6.03,'FQE V10  |  Finite-bandwidth coherent release',fontsize=20,fontweight='bold')
text(.25,5.63,'Passive auxiliary-resonator architecture · exact reduced-mode model, not fabrication CAD',fontsize=11,color=gray)
# electron line and selection network
text(.30,5.05,'Gaussian electron packet',fontsize=10,color=teal,fontweight='bold');arr((.35,4.80),(2.10,4.80),teal)
for x,name in [(1.10,'A'),(2.45,'B'),(3.80,'C')]:
 ax.add_patch(Circle((x,4.0),.37,edgecolor=navy,facecolor=light,lw=1.5));text(x,4.0,name,ha='center',va='center',fontweight='bold')
for x1,x2,l in [(1.47,2.08,'v'),(2.82,3.43,'w')]:
 ax.plot([x1,x2],[4,4],color=navy,lw=1.5);text((x1+x2)/2,4.18,l,ha='center')
text(2.45,3.45,'T³: common recoil harmonics',ha='center',fontsize=9,color=gray)
for x in (1.10,3.80):ax.plot([x,x],[3.63,3.10],color=teal,lw=1.5)
ax.plot([1.10,3.80],[3.10,3.10],color=teal,lw=1.5)
arr((2.45,3.10),(2.45,2.72),teal);block(.85,1.92,3.20,.75,'Coherent selector z','Möbius / Z₂ sign: (399, 0, −40)/401')
arr((4.05,2.30),(4.75,2.30),teal);block(4.75,1.92,2.20,.75,'Auxiliary mode b','solid-torus loop candidate')
text(4.40,2.60,'J',ha='center',fontweight='bold',color=teal);arr((6.95,2.30),(8.05,2.30),teal);text(7.5,2.58,'Γ',ha='center',fontweight='bold',color=teal)
block(8.05,1.92,3.30,.75,'Designated output','y(t) = √Γ b(t)')
arr((2.45,1.92),(2.45,1.40),amber);text(2.45,1.22,'intrinsic loss γ',ha='center',color=amber,fontsize=9)
# right parameters
text(5.0,5.02,'Nominal inherited 1 eV target',fontsize=12,fontweight='bold')
for i,s in enumerate(['κ = 1.31933 × 10⁸ s⁻¹; γ/κ = 5 × 10⁻⁷','Γ/κ = 10⁴; J = √(κΓ)/2','Γ = 1.31933 × 10¹² s⁻¹; J = 6.59665 × 10⁹ s⁻¹','Release window: T = 10/(γ + κ) ≈ 75.8 ns']):text(5.0,4.66-i*.34,s,fontsize=10,color=gray)
ax.plot([.25,11.65],[.94,.94],color='#c6d0d9',lw=1)
text(.30,.64,'Gate OFF before release: electron decoupled; ancillary mode initially vacuum. Phase-aligned common port required.',fontsize=10,color=gray)
text(.30,.30,'Not certified: material dispersion, 3D apertures and guides, switch energy, spectator coupling and actual Q.',fontsize=10,color=amber)
fig.subplots_adjust(left=.015,right=.985,top=.985,bottom=.015);fig.savefig(p/'bandwidth_blueprint_v10.pdf');plt.close(fig)
