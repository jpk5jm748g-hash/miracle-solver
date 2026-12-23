"""Vector logical design, not a fabricated hardware schematic."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle
root=Path(__file__).resolve().parents[1]
fig,ax=plt.subplots(figsize=(10,6)); ax.set_xlim(0,10);ax.set_ylim(0,6);ax.axis('off')
ax.text(.35,5.75,'Controlled-cut thermal recovery | R09',fontsize=17,weight='bold',va='top')
ax.text(.35,5.32,'Logical architecture • exact conditional inverse, nominal Hamiltonian',fontsize=10,color='#42546a')
# cell chain with fixed cuts
for j in range(7):
    x=1.05+1.3*j
    ax.add_patch(FancyBboxPatch((x-.43,3.95),.86,.78,boxstyle='round,pad=.03',fc='#eaf0f8' if 1<=j<=5 else '#f1f1f1',ec='#7f90a5'))
    ax.text(x,4.52,f'c{j-3}',ha='center',fontsize=10);ax.text(x,4.13,f'd{j-3}',ha='center',fontsize=10,weight='bold' if j==3 else 'normal')
    if j<6:
        col='#ac3636' if j in [1,4] else '#6b7280';ax.plot([x+.43,x+.87],[4.15,4.15],color=col,lw=2.1,ls='--' if j in [1,4] else '-')
        if j in [1,4]:ax.text(x+.65,4.39,'CUT',ha='center',fontsize=8,color=col,weight='bold')
ax.add_patch(Rectangle((1.78,3.79),6.33,1.08,fill=False,ec='#315a86',lw=1.4,ls=':'))
ax.text(5.14,3.64,'Retained cells (illustration)',ha='center',fontsize=9,color='#315a86')
ax.annotate('Encoded qubit',xy=(5.39,4.15),xytext=(5.9,4.98),ha='center',fontsize=9,arrowprops=dict(arrowstyle='->',color='#26374b'))
def box(x,y,w,h,t,fc='#eaf0f8'):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.045',fc=fc,ec='#62748a',lw=1));ax.text(x+w/2,y+h/2,t,ha='center',va='center',fontsize=10)
def arr(a,b):ax.add_patch(FancyArrowPatch(a,b,arrowstyle='-|>',mutation_scale=13,color='#45566a',lw=1.2))
box(.35,2.28,2.0,.8,'Prepare logical\n+ Gibbs marginal');box(2.70,2.28,1.7,.8,'Evolve\n$U(t)$');box(4.75,2.28,2.1,.8,'Measure controls\nin Z basis');box(7.22,2.28,2.40,.8,'Find nearest\nclosed bonds')
for x,y in [(2.35,2.70),(4.4,4.75),(6.85,7.22)]:arr((x,2.68),(y,2.68))
box(5.0,.95,2.45,.75,'Success: invert central\nsegment; retain data 0','#e2f3ee');box(7.90,.95,1.75,.75,'Failure: output\n$I/2$','#f7e7e4');arr((8.1,2.28),(6.23,1.70));arr((8.8,2.28),(8.78,1.70));ax.text(5.52,.72,'flag = 1',fontsize=9,color='#1c6959');ax.text(8.22,.72,'flag = 0',fontsize=9,color='#953c37')
ax.text(.35,.35,'Scope: ideal logical operations; no fabricated hardware, pulse-level calibration or measured fidelity.',fontsize=9,color='#42546a');fig.savefig(root/'figures/r09_decoder_blueprint.pdf',bbox_inches='tight',pad_inches=.12);plt.close(fig)
