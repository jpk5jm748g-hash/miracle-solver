"""Functional metrology/control blueprint; deliberately no unmeasured device parameters."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
ROOT=Path(__file__).resolve().parents[1]
f,ax=plt.subplots(figsize=(11.5,6.2));ax.set(xlim=(0,12),ylim=(0,6.2));ax.axis('off')
def block(x,y,w,h,txt,fc='#EAF2F8'):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.055',fc=fc,ec='#28475D',lw=1.1));ax.text(x+w/2,y+h/2,txt,fontsize=8.3,ha='center',va='center',color='#183044')
def arrow(x1,y1,x2,y2,color='#35566D',ls='-'):
    ax.add_patch(FancyArrowPatch((x1,y1),(x2,y2),arrowstyle='-|>',mutation_scale=10,color=color,lw=1.15,linestyle=ls))
ax.text(.2,5.93,'R06  |  finite-window APV control and calibration blueprint',weight='bold',fontsize=15,color='#183044')
ax.text(.2,5.57,'Functional interfaces and acceptance gates; component ratings and physical transfer remain unmeasured.',fontsize=9,color='#526677')
block(.2,4.05,1.65,.86,'Laser + phase\nreference / LO');block(2.15,4.05,1.75,.86,'AOM/EOM\nphase + reversal');block(4.25,3.92,2.25,1.12,'Cs interaction +\npassive ring / bypass\nCW / CCW','#E3F1E5');block(6.85,4.05,1.95,.86,'Balanced detector\nTIA + ADC');block(9.15,3.92,2.55,1.12,'Synchronized estimator\nWalsh + residuals\nconfidence interval','#F0EBF7')
for x1,x2 in [(1.85,2.15),(3.9,4.25),(6.5,6.85),(8.8,9.15)]:arrow(x1,4.48,x2,4.48)
block(.2,2.03,2.6,1.03,'Clock + FPGA state machine\nload $u_j$, reversal word\nwait / gate / record');block(3.12,2.03,2.6,1.03,'Monitor E, B, polarization\nring loss $a$, coupling $r$\nfrequency / timing');block(6.04,2.03,2.6,1.03,'Auxiliary injections\nknown $+/-$ reference\nmeasure transfer $M$');block(8.96,2.03,2.74,1.03,'Acceptance gate\n$\\rho(G)<1$, noise bound\nvalid calibration / nulls','#F8EFE0')
arrow(1.5,3.06,3.0,4.05);arrow(4.42,3.06,5.38,3.92);arrow(7.34,3.06,7.84,4.05);arrow(10.33,3.06,10.43,3.92)
for x1,x2 in [(2.8,3.12),(5.72,6.04),(8.64,8.96)]:arrow(x1,2.53,x2,2.53)
ax.text(.24,1.55,'Time sequence (per reversal setting)',weight='bold',fontsize=10,color='#183044')
segments=[('reset / empty',1.9),('prepare',1.6),('bins $0\\ldots L-1$',3.1),('reference / null',2.45),('validate',2.05)]
x=.25
for j,(txt,w) in enumerate(segments):
    block(x,.65,w,.55,txt,['#EDF1F5','#E3F1E5','#EAF2F8','#F0EBF7','#F8EFE0'][j]);x+=w+.13
ax.text(.25,.18,'Report photons, round-trip time, discarded output, reference resources, field states and calibration covariance separately.',fontsize=8.2,color='#526677')
f.savefig(ROOT/'data/r06_blueprint.pdf',bbox_inches='tight');plt.close(f)
