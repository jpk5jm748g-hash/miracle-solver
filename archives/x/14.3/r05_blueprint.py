import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle,FancyArrowPatch
fig,ax=plt.subplots(figsize=(9,5));ax.set(xlim=(0,12),ylim=(0,7));ax.axis('off')
def box(x,y,w,h,t,c='#eaf1f7'):
 ax.add_patch(Rectangle((x,y),w,h,facecolor=c,edgecolor='#28475e'));ax.text(x+w/2,y+h/2,t,ha='center',va='center',fontsize=8)
def ar(a,b,c='#a9491e',ls='-'):
 ax.add_patch(FancyArrowPatch(a,b,arrowstyle='-|>',mutation_scale=10,color=c,linestyle=ls,linewidth=1.2))
ax.text(.3,6.65,'R05 | Multimode pump ring and supervisory control',fontsize=14,weight='bold')
box(.3,4.8,1.6,.7,'1020.45 nm\n20 W pump');box(2.2,4.8,1.4,.7,'AM / PM\nactuator');box(3.9,4.8,1.4,.7,'Input coupler\n1.2%');ar((1.9,5.15),(2.2,5.15));ar((3.6,5.15),(3.9,5.15));ar((5.3,5.15),(6,5.15))
ax.add_patch(Rectangle((5.7,3.35),3.2,2.65,fill=False,edgecolor='#278080',linestyle='--'));ax.text(7.3,5.75,'Cold vacuum region',ha='center',fontsize=8)
box(6,4.8,2.6,.7,'24 x 24 x 5 mm crystal\nAR targets; finite aperture','#ddf2ef');ar((8.6,5.15),(10.5,5.15));ar((10.5,5.15),(10.5,3.8));box(9.3,3.1,2.4,.7,'Equivalent focusing optic\n1 m reduced path');ar((10.5,3.1),(10.5,2.5));ar((10.5,2.5),(4.6,2.5));ar((4.6,2.5),(4.6,4.8));ax.text(7.7,2.7,'Warm return / rejected modes',ha='center',fontsize=8)
box(6.15,3.65,2.3,.55,'Fluorescence / warm dump','#fff3d9');ar((7.3,4.8),(7.3,4.2),'#a98129')
box(.3,2.7,2.6,.65,'Photodiode / phase detector');ar((4.6,3.6),(2.9,3.05),'#63538d','--');box(.3,1.35,2.6,.7,'Digital controller\nfinite delay / output limits');ar((1.6,2.7),(1.6,2.05),'#63538d');ar((1.6,1.35),(2.9,4.8),'#63538d','--');box(3.8,.7,3.0,.65,'Independent thermometry\nfluorescence + reference');ar((7.3,3.35),(5.3,1.35),'#278080','--');ar((3.8,1.03),(2.9,1.65),'#63538d','--');box(7.3,.7,4.1,.65,'Vacuum / RGA / power interlocks\nbeam enclosure and shutdown');ar((7.3,1.03),(2.9,1.5),'#63538d','--');ax.text(.3,.2,'Functional blueprint only; no validated coating, mirror, actuator or fabrication specification.',fontsize=8)
fig.tight_layout();fig.savefig('r05_blueprint.pdf',bbox_inches='tight')
