from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import Circle,Rectangle
root=Path(__file__).resolve().parents[1]
fig,ax=plt.subplots(figsize=(6.5,4.8));ax.set_aspect('equal');ax.axis('off');ax.set_xlim(-1.65,5.8);ax.set_ylim(-.5,5.8)
col='#142433';acc='#087e8b'
# stacked parallel RCSJ rectangles and shared rails
for i in range(3):
 ytop=5.1-i*1.65;ybot=ytop-1.3;ym=(ytop+ybot)/2
 for yy in [ytop,ybot]:ax.plot([1.0,4.4],[yy,yy],lw=1.5,color=col)
 for x in [1.35,2.7,4.05]:
  ax.plot([x,x],[ytop,ym+.22],lw=1.45,color=col);ax.plot([x,x],[ym-.22,ybot],lw=1.45,color=col)
 ax.add_patch(Rectangle((1.19,ym-.17),.32,.34,fill=False,lw=1.5,ec=col));ax.plot([1.23,1.47],[ym-.12,ym+.12],color=col,lw=1.1);ax.plot([1.23,1.47],[ym+.12,ym-.12],color=col,lw=1.1)
 ax.add_patch(Rectangle((2.61,ym-.22),.18,.44,fill=False,lw=1.45,ec=col))
 ax.plot([3.83,4.27],[ym+.075,ym+.075],lw=1.6,color=col);ax.plot([3.83,4.27],[ym-.075,ym-.075],lw=1.6,color=col);ax.plot([4.05,4.05],[ym+.075,ym+.22],lw=1.45,color=col);ax.plot([4.05,4.05],[ym-.22,ym-.075],lw=1.45,color=col)
 ax.text(.93,ym,'JJ '+str(i+1),ha='right',va='center',fontsize=10,color=col);ax.text(3.0,ym,'R',ha='left',va='center',fontsize=10,color=col);ax.text(4.43,ym,'C',ha='left',va='center',fontsize=10,color=col)
 if i<2:ax.plot([2.7,2.7],[ybot,ytop-1.65],color=col,lw=1.5)
 ax.annotate('',xy=(5.15,ybot+.08),xytext=(5.15,ytop-.08),arrowprops={'arrowstyle':'<->','color':acc,'lw':1.25});ax.text(5.25,ym,f'$V_{i+1}$',va='center',fontsize=10,color=acc)
ax.plot([1,-.65],[5.1,5.1],color=col,lw=1.45);ax.plot([-.65,-.65],[5.1,3.06],color=col,lw=1.45);ax.plot([-.65,-.65],[2.14,.5],color=col,lw=1.45);ax.plot([-.65,1],[.5,.5],color=col,lw=1.45)
ax.add_patch(Circle((-.65,2.6),.46,fill=False,ec=col,lw=1.5));ax.annotate('',xy=(-.65,2.93),xytext=(-.65,2.27),arrowprops={'arrowstyle':'->','lw':1.3,'color':col});ax.text(-1.24,2.6,'$I(t)$',ha='right',va='center',color=col,fontsize=12)
ax.text(2.7,5.55,'Single-source series RCSJ stack',fontsize=12,ha='center',weight='semibold',color=col);ax.text(2.7,-.12,'Observation ports are unloaded; the source has finite required compliance.',fontsize=8.5,ha='center',color=col)
fig.tight_layout();fig.savefig(root/'figures/series_stack_r04.pdf',bbox_inches='tight');fig.savefig(root/'figures/series_stack_r04.svg',bbox_inches='tight');plt.close(fig)
