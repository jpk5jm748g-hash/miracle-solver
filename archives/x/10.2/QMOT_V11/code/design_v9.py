from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
root=Path(__file__).resolve().parents[1]
fig,ax=plt.subplots(figsize=(10,2.6));ax.set(xlim=(0,10),ylim=(0,3));ax.axis('off')
for k,x in enumerate([1.3,3.1,4.9,6.7,8.5]):
 ax.add_patch(FancyBboxPatch((x-.55,1.2),1.1,.65,boxstyle='round,pad=.04',fc=['#f1d2c8','#dce9ee','#dce9ee','#dce9ee','#d5e9df'][k],ec='#254154'));ax.text(x,1.525,['Hot MW\n$a$','Cold 1\n$i$','Cold 2\n$i$','Cold 3\n$i$','Output\n$b$'][k],ha='center',va='center');ax.annotate('',(x,.55),(x,1.18),arrowprops={'arrowstyle':'->'});ax.text(x,.34,'Loss bath',ha='center',fontsize=9)
 if k<4:ax.annotate('',(x+1.23,1.53),(x+.57,1.53),arrowprops={'arrowstyle':'<->'});ax.text(x+.9,1.91,['$J$','$L_2$','$L_3$','$L_4$'][k],ha='center')
ax.annotate('',(.72,1.53),(.08,1.53),arrowprops={'arrowstyle':'->'});ax.text(.4,1.88,'MW in',ha='center',fontsize=9);ax.annotate('',(9.9,1.53),(9.07,1.53),arrowprops={'arrowstyle':'->'});ax.text(9.55,1.88,'Optical out',ha='center',fontsize=9);ax.text(5,2.58,'Five-mode passive network (functional blueprint, not a fabrication mask)',ha='center',weight='bold');ax.text(5,.03,'First link is the only hot/cold cut; cold links and output loading are adjustable.',ha='center',fontsize=9)
fig.tight_layout();fig.savefig(root/'figures/chain_v9.pdf',bbox_inches='tight');fig.savefig(root/'figures/chain_v9.svg',bbox_inches='tight');plt.close(fig)
