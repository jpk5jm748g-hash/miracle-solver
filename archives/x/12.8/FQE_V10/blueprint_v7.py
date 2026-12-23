"""Draw a solver-input schematic of the analytical cavity benchmark (not fabrication-ready)."""
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Circle, FancyArrowPatch
p=Path(__file__).resolve().parent
fig,ax=plt.subplots(figsize=(8.2,4.2)); ax.set_xlim(0,12);ax.set_ylim(0,6);ax.axis('off')
# longitudinal cut; axial length compressed deliberately
ax.add_patch(Rectangle((.75,2),7,2,facecolor='#e4edf6',edgecolor='#29425b',lw=1.5));ax.add_patch(Rectangle((.75,2.65),7,.7,facecolor='white',edgecolor='#29425b',lw=1.2))
for x in [.65,7.75]:ax.add_patch(Rectangle((x,1.9),.1,2.2,color='#515b63'))
ax.plot([.7,7.8],[1.95,1.95],color='#515b63',lw=2);ax.plot([.7,7.8],[4.05,4.05],color='#515b63',lw=2)
ax.annotate('',xy=(7.5,3),xytext=(.95,3),arrowprops=dict(arrowstyle='->',color='#20604b',lw=1.8));ax.text(4.25,3.15,'electron axis; axial bias $B_z$',ha='center',fontsize=9,color='#20604b')
ax.annotate('',xy=(.75,1.38),xytext=(7.75,1.38),arrowprops=dict(arrowstyle='<->',color='#333'));ax.text(4.25,1.03,r'$L=m\pi/q$ (longitudinal length compressed)',ha='center',fontsize=9)
ax.text(4.25,3.67,'dielectric annulus, $n=2.5$',ha='center',fontsize=9);ax.text(4.25,2.32,'ideal closed PEC boundary',ha='center',fontsize=9)
ax.text(.75,4.4,'End caps: no electron/optical ports in solved model',fontsize=9);ax.text(.75,5.05,'A  Longitudinal section',fontsize=11,weight='bold')
# transverse cut
cx,cy=10.0,3.05; r=1.28; ratio=.3/.9083237439
ax.add_patch(Circle((cx,cy),r,fc='#e4edf6',ec='#515b63',lw=2));ax.add_patch(Circle((cx,cy),r*ratio,fc='white',ec='#29425b',lw=1.2));ax.plot(cx,cy,'o',color='#20604b',ms=3)
ax.annotate('',xy=(cx+r*ratio,cy),xytext=(cx,cy),arrowprops=dict(arrowstyle='->',color='#333'));ax.text(cx+.07,cy+.12,'$a$',fontsize=10)
ax.annotate('',xy=(cx,cy-r),xytext=(cx,cy),arrowprops=dict(arrowstyle='->',color='#333'));ax.text(cx+.1,cy-.92,'$b$',fontsize=10)
ax.text(8.7,5.05,'B  Cross-section',fontsize=11,weight='bold');ax.text(cx,.9,'50 keV benchmark\n$a=300$ nm; $b\simeq908.3$ nm',ha='center',fontsize=9)
fig.text(.5,.035,'Analytical reference geometry only. Actual apertures, supports, dispersion, and ports require new boundary solves.',ha='center',fontsize=8)
fig.savefig(p/'cavity_blueprint_v7.pdf',bbox_inches='tight');plt.close(fig)
