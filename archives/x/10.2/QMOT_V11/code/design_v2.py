"""Dimensioned functional schematic only, not a fabrication mask."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle, FancyArrowPatch
P=Path(__file__).resolve().parents[1]/'figures'
fig,ax=plt.subplots(figsize=(7.1,4.5),layout='constrained');ax.set(xlim=(0,12),ylim=(0,7),aspect='equal');ax.axis('off')
ax.add_patch(Rectangle((.2,.5),11.6,6,fill=False,ec='#65758b',lw=1.2));ax.text(.45,6.15,'Direct electro-optic branch: functional plan',weight='bold',size=11)
ax.add_patch(Rectangle((.95,2.9),2.25,1.8,fc='#e8eef6',ec='#344d67'));ax.text(2.075,3.8,'5 GHz LC\n100 fF / 10.13 nH',ha='center',va='center',size=9);ax.plot([.3,.95],[3.8,3.8],color='#344d67',lw=2);ax.text(.4,3.35,'RF port',size=8)
ax.plot([3.2,5.6],[3.8,3.8],color='#344d67',lw=2);ax.add_patch(Rectangle((5.6,2.3),3.8,2.55,fc='#edf6f5',ec='#187c7b',ls='--'));ax.text(7.5,2.08,'EO overlap region / electrode pair',ha='center',size=8)
for x in [6.6,8.4]:ax.add_patch(Circle((x,3.55),.72,fill=False,ec='#187c7b',lw=3))
ax.text(7.5,3.55,'J',ha='center',va='center',weight='bold',size=10);ax.plot([5.1,11.4],[4.6,4.6],color='#187c7b',lw=2);ax.text(5.1,4.86,'Pump input',size=8);ax.text(10.0,4.86,'Optical out',size=8);ax.text(7.5,5.45,'Coupled rings: R = 50 um; target doublet 5 GHz',ha='center',size=9)
ax.text(.45,1.45,'Loaded linewidth: 20 MHz each; target direct coupling: 10.6066 MHz',size=9);ax.text(.45,.95,'Electrode gaps, ring cross sections, switch layout and material tensors: unverified.',size=8);fig.savefig(P/'direct_EO_design.pdf');fig.savefig(P/'direct_EO_design.svg');plt.close(fig)
