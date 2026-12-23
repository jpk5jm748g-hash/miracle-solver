"""Functional cyclic ledger blueprint; not construction-ready electronics."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import json
P=Path(__file__).resolve().parent
j=json.load(open(P/'cyclic_buffer_v12.json'))['rows'][-1]
fig,ax=plt.subplots(figsize=(11.7,8.3));ax.set_xlim(0,12);ax.set_ylim(0,8.2);ax.axis('off')
ink='#17324c'; teal='#137a7d'; soft='#eef5f7'; amber='#9a6121'
def box(x,y,w,h,title,sub,col=ink):
 ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.03,rounding_size=.09',facecolor=soft,edgecolor=col,linewidth=1.4));ax.text(x+w/2,y+h*.67,title,ha='center',va='center',color=col,fontsize=11,weight='bold');ax.text(x+w/2,y+h*.27,sub,ha='center',va='center',fontsize=8.3,color=ink)
def arr(x,y,X,Y,label='',color=ink,rad=0):
 ax.add_patch(FancyArrowPatch((x,y),(X,Y),arrowstyle='-|>',mutation_scale=13,connectionstyle=f'arc3,rad={rad}',color=color,lw=1.5));
 if label:ax.text((x+X)/2,(y+Y)/2+.14,label,ha='center',va='bottom',fontsize=8,color=color,bbox=dict(fc='white',ec='none',pad=.5))
ax.text(.45,7.82,'V12 | CYCLIC SOURCE-RETURN CONTROL',color=ink,weight='bold',fontsize=19)
ax.text(.45,7.43,'Functional energy boundary and periodic-state qualification • dimensionless benchmark',color=ink,fontsize=10)
box(.5,5.58,2.25,1.0,'Grid / meter','gross input G, auxiliary A')
box(3.5,5.58,2.55,1.0,'Source conversion','demand: positive port / ηs')
box(7.0,5.58,2.3,1.0,'Interaction port','measured signed F(t)')
box(9.95,5.58,1.55,1.0,'Collection','matched pair count')
arr(2.75,6.08,3.5,6.08);arr(6.05,6.08,7.0,6.08,'+ work');arr(9.3,6.08,9.95,6.08)
box(3.5,3.65,2.55,1.0,'Buffer / state meter','0 ≤ s ≤ C; start = end',teal)
box(7.0,3.65,2.3,1.0,'Return conversion','eligible return: ρ · W−',teal)
arr(8.15,5.58,8.15,4.65,'− work',teal);arr(7.0,4.15,6.05,4.15,'charge',teal);arr(4.78,4.65,4.78,5.58,'discharge',teal)
box(.5,3.65,2.25,1.0,'Reset / gate','verify state and losses',amber)
arr(3.5,4.15,2.75,4.15,'s(T)',amber);arr(1.62,4.65,1.62,5.58,'enable next cycle',amber)
ax.plot([.5,11.5],[3.05,3.05],color='#a7b7c4',lw=1)
ax.text(.55,2.75,'MODEL TARGETS (REFINED EVENT PATH)',weight='bold',color=ink,fontsize=11)
for i,(t,val) in enumerate([('Spill-free capacity C*',f"{j['zero_spill_capacity']:.8f}"),('Cyclic start stock',f"{j['rows'][-1]['start']:.8f}"),('Cyclic efficiency',f"{100*j['ideal_credit_efficiency']:.5f}%")]):
 x=.55+i*3.75;ax.text(x,2.34,t,color=ink,fontsize=9);ax.text(x,1.93,val,color=teal,fontsize=19,weight='bold')
ax.text(.55,1.22,'Acceptance gate: close signed energy ledger; require identical initial/terminal storage, verified reset,',fontsize=9.4,color=ink)
ax.text(.55,.92,'qualified source, transport, radiation protection, rated conversion/storage and measured losses.',fontsize=9.4,color=ink)
ax.text(.55,.45,'NOT A FABRICATION DRAWING. No physical ratings or component performance inferred from this model.',fontsize=9.6,color=amber,weight='bold')
fig.savefig(P/'v12_cyclic_blueprint.pdf',bbox_inches='tight',pad_inches=.2);fig.savefig(P/'v12_cyclic_blueprint.png',dpi=170,bbox_inches='tight',pad_inches=.2);plt.close(fig)
