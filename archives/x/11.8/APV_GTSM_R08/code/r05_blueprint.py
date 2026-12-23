"""Conceptual block diagram, not a certified device layout or measured circuit."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Circle
p=Path(__file__).resolve().parents[1]
fig,ax=plt.subplots(figsize=(10.5,4.7));ax.set_xlim(0,10.5);ax.set_ylim(0,4.7);ax.axis('off')
def block(x,y,w,h,text,color='#EAF1F6'):
 ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.06',facecolor=color,edgecolor='#274356',linewidth=1.05));ax.text(x+w/2,y+h/2,text,ha='center',va='center',fontsize=9,color='#183044')
def link(a,b):
 ax.add_patch(FancyArrowPatch(a,b,arrowstyle='-|>',mutation_scale=11,color='#385A70',linewidth=1.25))
block(.2,2.35,1.52,.78,'Frequency-locked\nlaser / reference');block(2.0,2.35,1.65,.78,'AOM + EOM\nfield / helicity');block(4.02,2.22,2.24,1.05,'Cs interaction region\nring / direct path\nCW–CCW switching','#E5F1E8');block(6.58,2.35,1.6,.78,'Balanced optical\nreadout');block(8.47,2.35,1.81,.78,'ADC + estimator\nWalsh / intervals')
for x1,x2 in [(1.72,2),(3.65,4.02),(6.26,6.58),(8.18,8.47)]:link((x1,2.74),(x2,2.74))
block(.5,.47,2.55,.8,'Master clock / FPGA\ninterleaved reversals');block(3.8,.47,2.55,.8,'E/B probes, cavity monitor\nempty-cell null');block(7.35,.47,2.48,.8,'Known ± sign references\nreadout gain + offset');
link((1.78,1.27),(2.8,2.35));link((5.07,1.27),(5.1,2.22));link((8.59,1.27),(7.38,2.35));
ax.plot([1.78,1.78,9.38,9.38],[1.27,1.65,1.65,2.35],color='#667D8C',linewidth=.9,linestyle='--');ax.text(5.7,1.72,'synchronized timing and recorded field states',ha='center',fontsize=8,color='#385A70',backgroundcolor='white')
ax.text(.2,4.26,'APV measurement and independent readout calibration',weight='bold',fontsize=15,color='#183044');ax.text(.2,3.82,'Logical interfaces only • optical, thermal and electromagnetic specifications remain unverified',fontsize=9,color='#526677')
fig.savefig(p/'data/r05_blueprint.pdf',bbox_inches='tight');plt.close(fig)
