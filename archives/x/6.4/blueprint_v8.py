"""Editable system-level blueprint, not a commissioned or validated hardware design."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Ellipse, FancyArrowPatch
root=Path(__file__).resolve().parent
fig,ax=plt.subplots(figsize=(7.2,5.1)); ax.set_xlim(0,12); ax.set_ylim(0,9); ax.axis('off')
blue='#194c70'; teal='#126c69'; gray='#53636d'; amber='#a65e0b'
def box(x,y,w,h,txt,color=blue,fs=9):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.08,rounding_size=0.12',ec=color,fc='white',lw=1.3))
    ax.text(x+w/2,y+h/2,txt,ha='center',va='center',fontsize=fs,color=color)
def arrow(a,b,txt=None,color=gray,ls='-'):
    ax.add_patch(FancyArrowPatch(a,b,arrowstyle='-|>',mutation_scale=11,color=color,lw=1.3,linestyle=ls))
    if txt: ax.text((a[0]+b[0])/2,(a[1]+b[1])/2+.18,txt,ha='center',fontsize=7,color=color)
ax.text(6,8.65,'Vacuum-pair conversion: experimental architecture',ha='center',fontsize=13,weight='bold',color=blue)
box(4.3,7.35,3.4,.85,'Metered energy source\n+ timing / interlocks')
box(.4,5.85,3.0,1.0,'Pulse A\nenergy + phase monitor')
box(8.6,5.85,3.0,1.0,'Pulse B\nenergy + phase monitor')
arrow((4.3,7.65),(1.9,6.85)); arrow((7.7,7.65),(10.1,6.85))
box(3.95,4.95,4.1,1.2,'Evacuated interaction region\nE-dominant overlap; field metrology',teal,9)
arrow((3.4,6.1),(3.95,5.65),color=teal); arrow((8.6,6.1),(8.05,5.65),color=teal)
box(.4,4.0,3,1.0,'Residual light / radiation\nenergy accounting',gray,8.5)
arrow((3.95,5.15),(3.4,4.65))
box(4.3,3.35,3.4,1.0,'Charge separation\n+ transport optics',teal)
arrow((6,4.95),(6,4.35))
box(2.0,1.8,3.3,.95,'Electron spectrometer\ncount + kinetic energy',teal)
box(6.7,1.8,3.3,.95,'Positron spectrometer\ncount + kinetic energy',teal)
arrow((5.0,3.35),(3.65,2.75)); arrow((7.0,3.35),(8.35,2.75))
box(3.1,.22,5.8,.85,'Energy ledger + background rejection\nsource / residual field / particles / losses',amber,9)
arrow((3.65,1.8),(4.6,1.07)); arrow((8.35,1.8),(7.4,1.07))
ax.text(6,-.09,'Conceptual block diagram only; no demonstrated Schwinger-scale source or collection efficiency.',ha='center',fontsize=7,color=gray)
fig.subplots_adjust(left=.02,right=.98,bottom=.055,top=.98)
fig.savefig(root/'v8_blueprint.pdf'); fig.savefig(root/'v8_blueprint.png',dpi=180); plt.close(fig)
