"""Vector functional architecture; not a fabrication drawing or certified safety circuit."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
R=Path(__file__).resolve().parents[1]
fig,ax=plt.subplots(figsize=(10.8,6.3));ax.set(xlim=(0,12),ylim=(0,7.4));ax.axis('off')
navy='#163450'; teal='#277e80'; pale='#e9f1f7'; gray='#51616a'
def box(x,y,w,h,txt,fc=pale,ec=navy,fs=10):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.045,rounding_size=0.09',facecolor=fc,edgecolor=ec,linewidth=1.3));ax.text(x+w/2,y+h/2,txt,ha='center',va='center',fontsize=fs,color=navy)
def ar(x,y,xx,yy,col=navy,sty='-|>',ls='-'):
    ax.add_patch(FancyArrowPatch((x,y),(xx,yy),arrowstyle=sty,mutation_scale=12,linewidth=1.4,color=col,linestyle=ls,shrinkA=1,shrinkB=1))
ax.text(.25,7.1,'MAC V12  |  Functional reactor and control architecture',fontsize=16,fontweight='bold',color=navy)
ax.text(.25,6.72,'Design intent only; dimensions, chemistry-specific settings and safety qualification are not certified.',fontsize=10,color=gray)
box(.3,4.9,1.75,.9,'Feed / inventory\naccounting')
box(2.6,4.65,2.45,1.4,'Enclosed reactor\nField / sound / light\nQualified containment',fc='#e4f3ef')
box(5.7,4.9,1.95,.9,'Protected product\nseparation')
box(8.25,4.9,1.7,.9,'Product assay\n& recovery')
box(10.35,4.9,1.35,.9,'Waste / gas\naccounting',fs=9)
ar(2.05,5.35,2.6,5.35);ar(5.05,5.35,5.7,5.35);ar(7.65,5.35,8.25,5.35);ax.plot([6.7,6.7,11.02],[5.8,6.22,6.22],c=gray,lw=1.25);ar(11.02,6.22,11.02,5.8,gray)
# recycle only intact verified feed
ar(6.7,4.9,6.7,4.25,teal);ax.plot([6.7,1.2],[4.25,4.25],c=teal,lw=1.4);ar(1.2,4.25,1.2,4.9,teal)
ax.text(1.30,4.06,'Intact-feed return',ha='left',fontsize=9,color=teal)
box(.3,2.45,2.05,.95,'Isolated field / acoustic\n/ optical actuators',fs=9)
box(3.0,2.45,2.1,.95,'Sensor acquisition\nB, p, T, flow, power')
box(5.75,2.45,2.0,.95,'State estimator\n& yield ledger')
box(8.35,2.45,2.2,.95,'Controller\n& command log')
ar(3.85,4.65,3.85,3.4,teal);ar(5.1,2.92,5.75,2.92);ar(7.75,2.92,8.35,2.92)
ax.plot([9.45,9.45,1.33],[2.45,2.02,2.02],c=navy,lw=1.25);ar(1.33,2.02,1.33,2.45)
ar(2.35,3.15,2.95,4.65,navy)
box(.3,.45,4.8,1.0,'Independent interlock inputs\nContainment, ventilation, CO/VOC detection\nThermal and pressure limits',fc='#f6eee4',fs=9)
box(5.75,.45,2.0,1.0,'Fail-safe enable\n& latched trip',fc='#f6eee4')
box(8.35,.45,2.2,1.0,'Safety-state monitor\n& immutable event log',fc='#f6eee4',fs=9)
ar(5.1,.95,5.75,.95);ar(7.75,.95,8.35,.95)
ax.plot([6.75,6.75,.15,.15],[1.45,1.72,1.72,2.92],c='#a65a2a',lw=1.3);ar(.15,2.92,.3,2.92,'#a65a2a');ax.text(3.6,1.80,'Independent actuator inhibit (concept)',ha='center',fontsize=9,color='#a65a2a')
fig.savefig(R/'figures/reactor_blueprint_v12.pdf',bbox_inches='tight',pad_inches=.12);plt.close(fig)
