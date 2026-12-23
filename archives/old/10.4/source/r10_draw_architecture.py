#!/usr/bin/env python3
"""Generate the R10 hardware-aware analytical block diagram (not a fabrication picture)."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from pathlib import Path
P=Path(__file__).resolve().parent.parent/'figures'
P.mkdir(exist_ok=True,parents=True)
fig,ax=plt.subplots(figsize=(12.3,5.9))
ax.set_xlim(0,12.4);ax.set_ylim(0,6.1);ax.axis('off')

def block(x,y,w,h,txt,style='round,pad=0.06',fs=9):
    patch=FancyBboxPatch((x,y),w,h,boxstyle=style,fill=False,linewidth=1.4)
    ax.add_patch(patch)
    ax.text(x+w/2,y+h/2,txt,ha='center',va='center',fontsize=fs)

def arrow(x1,y1,x2,y2,style='-|>'):
    ax.add_patch(FancyArrowPatch((x1,y1),(x2,y2),arrowstyle=style,mutation_scale=13,lw=1.2))

ax.text(6.2,5.72,'R10: four-tool quantum link, erasure-coded logical recovery and a repeater tree',ha='center',fontsize=13,fontweight='bold')
block(.2,3.2,1.8,1.4,'Ion memory\nQEC encoder\n[[5,1,3]]^h')
block(2.35,3.2,2,1.4,'Gaussian CD pulses\nSolid-torus rings\nDark A -> C bypass')
block(4.7,3.2,1.65,1.4,'T³ phase null\nMöbius rail swap\nStatic echo')
block(6.70,3.2,2.25,1.4,'Lossy fiber + conversion\nflagged erasure channel\neta(L) < 1')
block(9.3,3.2,2.65,1.4,'Ion receiver\n[[5,1,3]]^h decoder\nTwo erasures recovered')
for xa,xb in [(2.0,2.35),(4.35,4.7),(6.35,6.70),(8.95,9.3)]: arrow(xa,3.9,xb,3.9)
block(.4,1.0,3.7,.95,'Gaussian pilot covariance / active phase feedforward')
block(4.55,1.0,3.3,.95,'Syndrome + exact erasure flags')
block(8.45,1.0,3.55,.95,'Independent heralded Bell swaps, q > 0')
arrow(5.5,3.2,2.35,1.96)
arrow(10.5,3.2,6.1,1.96)
arrow(7.9,1.48,8.45,1.48)
ax.text(6.2,.3,'Only declared optical erasures and ideal gates are covered. Not arbitrary quantum noise or physically infinite-distance signalling.',ha='center',fontsize=8)
fig.tight_layout()
fig.savefig(P/'r10_four_tool_link.pdf',bbox_inches='tight')
fig.savefig(P/'r10_four_tool_link.png',dpi=180,bbox_inches='tight')
plt.close(fig)
print('R10 figure OK')
