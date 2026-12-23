from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
P=Path(__file__).resolve().parent
fig,ax=plt.subplots(figsize=(8.4,3.6)); ax.set(xlim=(0,10),ylim=(0,4));ax.axis('off')
for x,label,c in [(2,'A','#27734b'),(5,'B','#435c74'),(8,'C','#435c74')]:
 ax.add_patch(Circle((x,2.65),.58,fill=False,linewidth=2,edgecolor=c));ax.text(x,2.65,label,ha='center',va='center',fontsize=15,color=c);ax.text(x,3.46,r'$\omega_0$',ha='center',fontsize=11)
ax.plot([2.58,4.42],[2.65,2.65],lw=1.7,ls='--',color='#435c74');ax.text(3.5,2.93,r'$v=160\delta/401$',ha='center',fontsize=10)
ax.plot([5.58,7.42],[2.65,2.65],lw=3,color='#435c74');ax.text(6.5,2.93,r'$w=1596\delta/401$',ha='center',fontsize=10)
ax.annotate('electron vertex',xy=(2,2.04),xytext=(.65,1.46),arrowprops={'arrowstyle':'->','color':'#27734b'},color='#27734b',fontsize=11)
ax.text(5,1.34,r'$\omega_0-4\delta\qquad\omega_0\qquad\omega_0+4\delta$',ha='center',fontsize=13)
ax.text(5,.84,r'$z=(399,0,-40)/401\qquad b/g=401/399$',ha='center',fontsize=12)
ax.text(5,.22,'Coupled-mode target blueprint; no fabricated geometry or Maxwell port certification.',ha='center',fontsize=9,color='#435c74')
fig.savefig(P/'selection_blueprint_v8.pdf',bbox_inches='tight');plt.close(fig)
