import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle,FancyArrowPatch
fig,ax=plt.subplots(figsize=(10,3.4));ax.set_xlim(0,12);ax.set_ylim(0,4);ax.axis('off'); ax.set_title('R07 | Programmable two-port Mach–Zehnder release coupler',loc='left',fontweight='bold',fontsize=15)
for y in [1.1,2.8]:ax.plot([.6,11.4],[y,y],color='#387b9a',lw=2.5,zorder=0)
for x in [2.3,8.7]:
 ax.add_patch(Rectangle((x-.45,.72),.9,2.46,edgecolor='#253e55',facecolor='#dbe7ee'));ax.text(x,1.95,'50:50\nMMI',ha='center',va='center',fontsize=10)
for y,l in [(2.8,'+φ/2'),(1.1,'−φ/2')]:
 ax.add_patch(Rectangle((4.3,y-.26),2.4,.52,facecolor='#f1e1c1',edgecolor='#9d7935'));ax.text(5.5,y,l,ha='center',va='center',fontsize=12)
ax.text(.55,3.24,'Ring input',ha='left',fontsize=10);ax.text(.55,.58,'Vacuum port',ha='left',fontsize=10)
ax.text(11.4,3.24,'Ring return',ha='right',fontsize=10);ax.text(11.4,.58,'Target bus',ha='right',fontsize=10)
ax.text(5.5,3.55,'Differential phase actuator',ha='center',fontsize=10);ax.annotate('',xy=(5.5,3.10),xytext=(5.5,3.48),arrowprops={'arrowstyle':'->'})
ax.text(5.5,.12,r'$T_e=\sin^2(\phi/2)$    •    $\kappa_e=-\ln(1-T_e)/\tau_{rt}$    •    ideal lossless coupler model',ha='center',fontsize=11)
fig.savefig('coupler_blueprint_r07.pdf',bbox_inches='tight')
