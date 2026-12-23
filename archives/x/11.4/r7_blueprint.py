import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle, FancyArrowPatch
fig,ax=plt.subplots(figsize=(9,5.4));ax.set_xlim(0,10);ax.set_ylim(0,6);ax.set_aspect('equal');ax.axis('off')
for x,lab,sub,col in [(2.7,'Ring 1',r'$a_1=0.12,\ \tau_1$', '#176c91'),(7.3,'Ring 2',r'$a_2=0.04,\ \tau_2$', '#ba6d34')]:
 ax.add_patch(Circle((x,3.4),1.55,fill=False,lw=7,edgecolor=col,alpha=.8));ax.text(x,3.55,lab,ha='center',fontsize=13,weight='bold');ax.text(x,3.08,sub,ha='center',fontsize=12)
 ax.add_patch(Rectangle((x-.7,4.7),1.4,.35,fc='white',ec=col,lw=1.8));ax.text(x,5.22,'Loss / phase trim',ha='center',fontsize=10,color=col)
 ax.add_patch(FancyArrowPatch((x-.8,2.07),(x-.3,1.87),arrowstyle='-|>',mutation_scale=15,color=col,lw=2))
ax.add_patch(Rectangle((4.2,2.9),1.6,1,fc='#edf1f4',ec='#3d4b58',lw=1.5));ax.text(5,3.52,'Variable',ha='center',fontsize=10);ax.text(5,3.18,'coupler $c$',ha='center',fontsize=10)
ax.plot([1.1,8.9],[.95,.95],lw=2,color='#404a55');ax.annotate('Probe / monitor bus (loaded losses must be included)',(5,.95),(5,.3),ha='center',arrowprops=dict(arrowstyle='-',color='#404a55'),fontsize=10)
ax.plot([2.7,2.7],[1.85,1.1],ls='--',color='#404a55');ax.plot([7.3,7.3],[1.85,1.1],ls='--',color='#404a55')
ax.text(5,5.85,'Unequal-delay EP2 network | control and metrology topology',ha='center',fontsize=14,weight='bold')
ax.text(5,1.48,'Gaussian probe  |  T³ phase controls (if independently periodic)  |  Möbius exchange  |  Solid Torus rings',ha='center',fontsize=8.5)
fig.tight_layout();fig.savefig('r7_delay_blueprint.pdf',bbox_inches='tight');plt.close(fig)
