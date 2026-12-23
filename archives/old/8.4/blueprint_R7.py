from fractions import Fraction as F
import math
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch, Circle
lam=1550.; G0=2*math.pi/lam*math.sqrt(40)/.485; a=4*math.pi/(math.sqrt(3)*G0); h=20
fig,axes=plt.subplots(2,1,figsize=(8,5.6),gridspec_kw={'height_ratios':[2,1.3]})
ax=axes[0]; ax.set_xlim(0,12);ax.set_ylim(0,5);ax.axis('off')
for y in range(5):
 for x in range(12):
  ax.add_patch(Circle((x+.3+.42*(y%2),y+.3),.12,color='#39838b' if y>=3 else '#b86a4d',alpha=.65))
ax.add_patch(Rectangle((2,.05),8,4.9,fill=False,lw=1.6,ls='--',ec='#333333'))
ax.plot([0,12],[2.55,2.55],color='#173a66',lw=2)
ax.add_patch(FancyArrowPatch((.4,2.55),(11.5,2.55),arrowstyle='-|>',mutation_scale=17,lw=1.9,color='#173a66'))
ax.text(6,4.75,'+ bias: periodic gyromagnetic reference',ha='center',va='top',bbox={'facecolor':'white','alpha':.85,'edgecolor':'none'})
ax.text(6,.12,'− bias: time-reversed reference',ha='center',va='bottom',bbox={'facecolor':'white','alpha':.85,'edgecolor':'none'})
ax.text(2,2.83,'Port 1',ha='center',bbox={'facecolor':'white','edgecolor':'none','pad':1});ax.text(10,2.83,'Port 2',ha='center',bbox={'facecolor':'white','edgecolor':'none','pad':1})
ax.text(6,2.07,'Matched straight domain wall; dashed box = finite device',ha='center',bbox={'facecolor':'white','edgecolor':'none','pad':1},fontsize=9)
ax.set_title('(a) Plan view: coefficient pattern, not discrete holes or a lithography mask',loc='left',fontsize=10)
ax=axes[1];ax.set_xlim(0,12);ax.set_ylim(0,3);ax.axis('off')
ax.add_patch(Rectangle((.4,.45),9.3,.27,color='#737980'));ax.add_patch(Rectangle((.4,2.2),9.3,.27,color='#737980'))
ax.add_patch(Rectangle((.4,.72),4.65,1.48,color='#b86a4d',alpha=.22));ax.add_patch(Rectangle((5.05,.72),4.65,1.48,color='#39838b',alpha=.22));ax.plot([5.05,5.05],[.72,2.2],ls=':',color='#173a66')
ax.annotate('',xy=(10.05,2.2),xytext=(10.05,.72),arrowprops={'arrowstyle':'<->'});ax.text(10.3,1.45,'h = 20 nm',va='center',fontsize=9)
ax.annotate('',xy=(5.05,1.9),xytext=(5.05,.95),arrowprops={'arrowstyle':'->','color':'#173a66','lw':2});ax.text(5.3,1.45,'$E_z$',color='#173a66')
ax.text(.5,2.58,'Ideal PEC',fontsize=9);ax.text(.5,.14,'Ideal PEC',fontsize=9)
ax.set_title(f'(b) Cross-section: reference $\\lambda_*$ = 1550 nm, lattice period ≈ {a:.2f} nm',loc='left',fontsize=10)
fig.tight_layout();fig.savefig('blueprint_R7.pdf');fig.savefig('blueprint_R7.png',dpi=180);plt.close(fig)
print('lambda_nm',lam,'lattice_nm',a,'h_nm',h,'cutoff_ratio',lam/(2*h*math.sqrt(39*21)))
