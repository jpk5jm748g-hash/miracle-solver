"""R08 circuit and thermal specification; no mask-level or material validation."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
p=Path(__file__).resolve().parent
fig,ax=plt.subplots(figsize=(10.2,6.6));ax.set(xlim=(0,12),ylim=(0,8));ax.axis('off')
blue='#235989';green='#1c7568';purple='#72518c';dark='#27384a';gray='#576878'
def block(x,y,w,h,c,title,lines):
 ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.04,rounding_size=.12',fc='white',ec=c,lw=1.5));ax.text(x+w/2,y+h*.77,title,ha='center',va='center',fontsize=10,weight='bold',color=c);ax.text(x+w/2,y+h*.35,lines,ha='center',va='center',fontsize=9,color=dark)
def arrow(x,y,X,Y,label='',dy=.17):
 ax.add_patch(FancyArrowPatch((x,y),(X,Y),arrowstyle='<->',mutation_scale=11,lw=1.25,color=gray));ax.text((x+X)/2,(y+Y)/2+dy,label,ha='center',va='bottom',fontsize=8.5,color=gray)
ax.text(.18,7.72,'R08 / Dual-temperature quantum transducer',fontsize=17,weight='bold',color=dark)
ax.text(.18,7.3,'Circuit-level acceptance blueprint  •  nominal values, not a fabrication mask',fontsize=10,color=gray)
block(.17,5.05,3.04,1.78,blue,'Microwave LC','5 GHz; 1.59155 nH; 636.62 fF\nExternal 640.003 kHz\nInternal 1 kHz; cold input')
block(4.12,5.05,3.26,1.78,purple,'Piezoelastic bridge','5 GHz; AlN 1.140 µm ref.\nMechanical loss 100 Hz\nBath n ≤ 0.1 (warm option)')
block(8.28,5.05,3.53,1.78,green,'Optical doublet','1550 nm; split 5 GHz\nJ / 2π = 2.5 GHz; Np = 225\nGₒ / 2π = 1.5 MHz')
arrow(3.21,5.96,4.12,5.96,'150 kHz');arrow(7.38,5.96,8.28,5.96,'1.5 MHz')
block(.17,2.75,3.04,1.55,blue,'Cold RF island','Tₑ ≤ 20.0119 mK\nPₑ ≤ 3 fW\nGₑ = 1 nW/K')
block(4.12,2.75,7.69,1.55,green,'Warm optical/mechanical island','Tₘ ≤ 100.07199 mK; Pₘ ≤ 18.44527 pW\nGₘ = 0.3 nW/K; dissipative ports cool the selected 5 GHz mode')
arrow(3.21,3.53,4.12,3.53,'0.1 pW/K',.14)
ax.plot([1.69,1.69],[4.3,5.05],color=gray,lw=1.2);ax.plot([5.75,5.75],[4.3,5.05],color=gray,lw=1.2);ax.plot([10.04,10.04],[4.3,5.05],color=gray,lw=1.2)
block(.17,.72,11.64,1.12,dark,'20 mK common sink','Separate thermal links; verify full cryogenic tensor, leakage and actual heat loads. No geometric independence assumed.')
arrow(1.69,2.75,1.69,1.84,'RF anchor',.02);arrow(7.96,2.75,7.96,1.84,'mechanical/optical anchor',.02)
ax.text(.18,.25,'Acceptance only: finite common Maxwell–piezoelastic geometry, radiation and fabrication tolerance still unverified.',fontsize=9,color=gray)
fig.savefig(p/'blueprint_r08.pdf',bbox_inches='tight');plt.close(fig)
