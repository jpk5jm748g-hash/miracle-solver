from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Circle
p=Path(__file__).resolve().parents[1]/'figures'/'device_blueprint_r05.pdf'
fig,ax=plt.subplots(figsize=(8,4.5)); ax.set_xlim(0,12);ax.set_ylim(0,6.4);ax.axis('off')
def box(x,y,w,h,label,color='#dce9f6'):
 ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.08',facecolor=color,edgecolor='#34506a',linewidth=1.2));ax.text(x+w/2,y+h/2,label,ha='center',va='center',fontsize=9)
def arrow(a,b):ax.add_patch(FancyArrowPatch(a,b,arrowstyle='<->',mutation_scale=10,color='#34506a',linewidth=1.3))
box(.25,2.1,2.1,1.25,'Normal source\nflat occupation $f_L$');box(9.65,2.1,2.1,1.25,'Normal drain\nflat occupation $f_R$');
for x,y,l in [(4,3,'0'),(7.4,4.15,'1'),(7.4,1.8,'2')]:
 ax.add_patch(Circle((x,y),.36,fc='#fff',ec='#34506a',lw=1.5));ax.text(x,y,l,ha='center',va='center',fontsize=11)
arrow((2.4,2.73),(3.62,2.95));arrow((4.34,3.12),(7.06,4.03));arrow((4.34,2.88),(7.06,1.92));arrow((7.4,2.18),(7.4,3.77));arrow((7.76,4.1),(9.6,3.12));arrow((7.76,1.85),(9.6,2.35));
ax.text(5.62,3.92,r'$t_{01}+i\lambda\sigma_x$',fontsize=9,ha='center');ax.text(5.62,2.02,r'$t_{02}+i\lambda\sigma_y$',fontsize=9,ha='center');ax.text(7.85,3.0,r'$t_{12}+i\lambda\sigma_z$',fontsize=9,ha='left');
box(4.45,4.85,3.6,.75,'Truncated vibrational coordinate\n'+r'$g n_0\otimes\tau_x$; reset bath','#e9f2e3');arrow((5.0,4.8),(4.2,3.36));
ax.text(6,.85,'Gaussian: molecular basis / covariance    |    T³: periodic reference only',ha='center',fontsize=9)
ax.text(6,.45,'Möbius: mirror involution, not a nonorientable wire    |    Solid torus: ring holonomy',ha='center',fontsize=9)
ax.text(6,6.15,'R05 conceptual nonsecular spin-transport test circuit',ha='center',fontsize=12,weight='bold');ax.text(6,5.84,'All sites spinful; onsite Hubbard U; drain spin-current analyzer',ha='center',fontsize=9)
fig.savefig(p,bbox_inches='tight');plt.close(fig)
