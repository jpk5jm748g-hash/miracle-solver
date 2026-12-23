import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
fig,ax=plt.subplots(figsize=(10,5.5)); ax.set(xlim=(0,10),ylim=(0,5.5)); ax.axis('off')
def box(x,y,w,h,t,fc='#eef3f8',ec='#294766',fs=10):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.06,rounding_size=0.08',facecolor=fc,edgecolor=ec,linewidth=1.2)); ax.text(x+w/2,y+h/2,t,ha='center',va='center',fontsize=fs,color='#152d44')
def arr(x,y,z,w,col='#294766',style='-|>'):
    ax.add_patch(FancyArrowPatch((x,y),(z,w),arrowstyle=style,mutation_scale=13,linewidth=1.3,color=col))
box(.25,3.65,1.55,.75,'Hot reservoir\n$\\beta_h,\\;\\kappa$', '#fbe9e4','#994b36');box(.25,2.45,1.55,.75,'Cold reservoir\n$\\beta_c,\\;\\kappa$', '#e7f0fc','#416a9c')
box(2.25,3.65,1.4,.75,'Hot qubit\n$\\epsilon_h$');box(2.25,2.45,1.4,.75,'Cold qubit\n$\\epsilon_c$');arr(1.8,4.03,2.25,4.03,style='<->');arr(1.8,2.83,2.25,2.83,style='<->')
box(4.05,2.45,1.8,1.95,'Tunable exchange\n$g(t)$\n$|10\\rangle\\leftrightarrow|01\\rangle$\nDrive / work port');arr(3.65,4.03,4.05,4.03,style='<->');arr(3.65,2.83,4.05,2.83,style='<->')
box(6.25,3.35,1.55,1.05,'Energy QND\npre / post');arr(5.85,3.87,6.25,3.87)
box(8.15,3.35,1.55,1.05,'Record memory\n$Z_n,Z_n\'$', '#f2edfb','#694f95');arr(7.8,3.87,8.15,3.87)
box(8.15,1.82,1.55,.95,'Compress / erase\n$T_m$', '#f2edfb','#694f95');arr(8.93,3.35,8.93,2.77)
box(4.05,.8,3.75,.85,'Timing controller: $x/g$ | $y/\\kappa$ | $t_0$\nNon-overlap, endpoint coupling off', '#e9f3ec','#36734f');arr(4.95,1.65,4.95,2.45,'#36734f');arr(7.02,1.65,7.02,3.35,'#36734f');arr(8.15,2.2,7.8,1.25,'#694f95')
ax.text(.3,5.15,'R05  |  Monitored exchange / thermalization circuit',fontsize=16,fontweight='bold',color='#152d44'); ax.text(.3,.18,'Thermal and drive energy ports are distinct. Arrows show logical connectivity, not a fabrication layout.',fontsize=9,color='#456');fig.savefig('blueprint_r05.pdf',bbox_inches='tight');plt.close(fig)
