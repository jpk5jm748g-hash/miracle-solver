#!/usr/bin/env python3
"""Vector technical drawing from the dimensioned R13 clearance model, not a simulated optical field."""
from pathlib import Path
from math import sqrt
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle,Rectangle
P=Path(__file__).resolve().parent
fig,axs=plt.subplots(1,2,figsize=(7.8,3.6),layout='constrained',gridspec_kw={'width_ratios':[1.25,1]})
navy='#16354b'; slate='#697d8d'; accent='#197b88'; tissue='#e8c1ae'; orange='#bd6b28'
a,b=axs
for ax in axs: ax.set_aspect('equal');ax.axis('off')
# A diagonal through largest square face, projected along the optical axis.
h=sqrt(8);w=2;tan=sqrt(49/51);env=h+w*tan
r=5.25;outer=6.25
# face z=0, sample extends -3 mm; pupil z=2.
a.add_patch(Rectangle((-h,-3),2*h,3,facecolor=tissue,edgecolor=navy,lw=1.1))
for sg in [-1,1]:
 a.plot([sg*h,sg*env],[0,w],color=accent,lw=1.4)
 a.plot([sg*h,sg*(h-w*tan)],[0,w],color=accent,lw=.7,alpha=.65)
 a.add_patch(Rectangle((sg*r if sg>0 else -outer,w),outer-r,1,facecolor='#b8c5cf',edgecolor=navy,lw=.9))
a.plot([-r,r],[w,w],color=navy,lw=1.2);a.plot([0,0],[-3.3,3.5],ls='--',lw=.6,color=slate)
a.annotate('',xy=(-r,3.35),xytext=(r,3.35),arrowprops=dict(arrowstyle='<->',color=navy,lw=.9));a.text(0,3.57,'10.50 mm clear pupil',ha='center',va='bottom',fontsize=9,color=navy)
a.annotate('',xy=(6.75,0),xytext=(6.75,2),arrowprops=dict(arrowstyle='<->',color=navy,lw=.9));a.text(7,1,'WD 2.00',rotation=90,va='center',fontsize=8,color=navy)
a.text(0,-1.45,'4 × 4 × 3 mm\nreference phantom',ha='center',va='center',fontsize=9,color=navy)
a.text(0,.55,'NA 0.7 in air',ha='center',va='center',fontsize=8,color=accent)
a.text(0,-3.6,'Diagonal section through largest face',ha='center',fontsize=8,color=slate)
a.set_xlim(-7.5,8.2);a.set_ylim(-4.1,4.4);a.set_title('A   Axial clearance',loc='left',fontsize=11,fontweight='bold',color=navy)
# Front pupil: face projection, nominal envelope and conservative tolerance.
b.add_patch(Circle((0,0),outer,facecolor='#d8e0e7',edgecolor=navy,lw=1))
b.add_patch(Circle((0,0),r,facecolor='white',edgecolor=navy,lw=1.1))
b.add_patch(Circle((0,0),4.9891,facecolor='none',edgecolor=orange,lw=1.0,linestyle='--'))
b.add_patch(Circle((0,0),env,facecolor='none',edgecolor=accent,lw=1.2,linestyle=':'))
b.add_patch(Rectangle((-2,-2),4,4,facecolor=tissue,edgecolor=navy,lw=.9))
b.text(0,0,'4 × 4 mm\nface',ha='center',va='center',fontsize=9,color=navy)
b.text(0,-6.8,'Tolerance envelope  r < 4.9891 mm',ha='center',fontsize=8,color=orange)
b.text(0,-7.5,'Clearance margin > 0.2609 mm',ha='center',fontsize=8,color=navy)
b.set_xlim(-6.8,6.8);b.set_ylim(-8,6.8);b.set_title('B   Front pupil envelope',loc='left',fontsize=11,fontweight='bold',color=navy)
fig.savefig(P/'figures/clearance_R13.pdf',metadata={'Title':'R13 receiver clearance envelope','Subject':'Geometrical design only; one scanning head'});plt.close(fig)
