"""Conceptual device / measurement schematic, not a fabrication design."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Ellipse
import numpy as np
F=Path(__file__).resolve().parents[1]/'figures'
fig,ax=plt.subplots(figsize=(10,5.3));ax.set(xlim=(0,10),ylim=(0,5.3));ax.axis('off')
def box(x,y,w,h,title,sub,c='#e9f0f7'):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.06',fc=c,ec='#30485e',lw=1.1));ax.text(x+w/2,y+h*.67,title,ha='center',va='center',fontsize=10,weight='bold');ax.text(x+w/2,y+h*.29,sub,ha='center',va='center',fontsize=8)
def arr(a,b,style='-|>',color='#334e68'):
    ax.add_patch(FancyArrowPatch(a,b,arrowstyle=style,color=color,mutation_scale=13,lw=1.4))
box(.15,2.05,2.0,1.2,'Normal source','Fermi reservoir, $m$ modes');box(7.85,2.05,2,1.2,'Normal drain','Fermi reservoir, $n$ modes');box(3.1,1.85,3.8,1.6,'Chiral junction / annular path','SOC + Coulomb + vibration','#edf6ee')
arr((2.15,2.65),(3.1,2.65),'<->');arr((6.9,2.65),(7.85,2.65),'<->');ax.text(2.6,2.98,'$W_L$',ha='center',fontsize=10);ax.text(7.4,2.98,'$W_R$',ha='center',fontsize=10)
box(3.65,4.05,2.7,.85,'Optical interrogation','helicity-resolved absorption');arr((5,4.05),(5,3.45));box(3.55,.28,2.9,.9,'Thermal environment','phonon / heat and load ledger');arr((5,1.18),(5,1.85),'<->')
ax.text(.2,4.92,'GTSM mathematical controls',fontsize=11,weight='bold',color='#16334a');ax.text(.2,4.45,'Gaussian: AO / noise',fontsize=9);ax.text(.2,4.12,'$T^3$: periodic leads / bulk',fontsize=9)
ax.text(7.03,4.45,'Möbius: mirror test, not topology',fontsize=9);ax.text(7.03,4.12,'Solid torus: optional ring path',fontsize=9)
ax.text(.22,.98,'Bias: $\\mu_L-\\mu_R$\nSource calibration',fontsize=9,va='top');ax.text(7.1,.98,'Spin-resolved drain readout\ncharge, spin, heat, sidebands',fontsize=9,va='top')
fig.savefig(F/'device_blueprint_r04.pdf',bbox_inches='tight');plt.close(fig)
