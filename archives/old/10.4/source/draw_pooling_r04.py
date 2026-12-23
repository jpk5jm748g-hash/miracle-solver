from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import json
ROOT=Path(__file__).resolve().parent.parent
r=json.loads((ROOT/'data'/'results_r04.json').read_text())['rows'][0]
fig,ax=plt.subplots(figsize=(12,5.6),dpi=170)
ax.set_xlim(-0.4,8.4);ax.set_ylim(-.8,4.3);ax.axis('off')
for stage in range(4):
    count=8//2**stage
    for i in range(count):
        width=(2**stage)*0.82
        x=(i+.5)*(8/count)
        y=stage*1.08
        label=(f'Segment {i+1}\nK0={r["pool_sizes"][stage]:,}' if stage==0
                else (f'Bell swap / q=0.5\nK{stage}={r["pool_sizes"][stage]:,}' if stage<3
                      else f'End-to-end Bell bank\nK3={r["pool_sizes"][stage]:,}'))
        fc=['#e9f1fb','#f2eceb','#ebf6ec','#e8ecff'][stage]
        rect=FancyBboxPatch((x-width/2,y),width,.75,boxstyle='round,pad=.035,rounding_size=.13',
                 linewidth=1.0,edgecolor='#505d6c',facecolor=fc)
        ax.add_patch(rect)
        ax.text(x,y+.39,label,ha='center',va='center',fontsize=8.2 if stage==0 else 9.2,color='#18334c')
        if stage>0:
            child_gap=(8/(8//2**(stage-1))) /2
            for child_x in [x-child_gap,x+child_gap]:
                ax.annotate('',xy=(x,y),xytext=(child_x,(stage-1)*1.08+.75),
                    arrowprops=dict(arrowstyle='-|>',lw=1.2,color='#51677c'))
ax.text(4,4.05,'R04 nested photonic pooling: M=8 / N optical links, k=3 swap layers',ha='center',fontsize=13,weight='bold')
ax.text(4,-.45,'Each branch uses independent heralded elementary Bell pairs. All swaps in the same layer run in parallel.',ha='center',fontsize=9)
fig.tight_layout(pad=1.0)
fig.savefig(ROOT/'figures'/'parallel_pooling_r04.pdf',bbox_inches='tight')
fig.savefig(ROOT/'figures'/'parallel_pooling_r04.png',bbox_inches='tight')
