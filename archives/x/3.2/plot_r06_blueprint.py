import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
fig,ax=plt.subplots(figsize=(11,6.3));ax.set(xlim=(0,11),ylim=(0,6.3));ax.axis('off')
navy='#1b3856'; green='#1c6853'; red='#9b463b'; purple='#644d87'; gray='#536375'
def box(x,y,w,h,text,fc='#edf2f8',ec=navy,fs=9.5):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.05,rounding_size=.07',facecolor=fc,edgecolor=ec,linewidth=1.3));ax.text(x+w/2,y+h/2,text,ha='center',va='center',fontsize=fs,color=navy)
def ar(x,y,z,w,c=navy,style='-|>'):
    ax.add_patch(FancyArrowPatch((x,y),(z,w),arrowstyle=style,mutation_scale=13,color=c,linewidth=1.25))
ax.text(.3,6.0,'R06  |  Minimal three-label current register and finite-time thermal reset',fontsize=15,fontweight='bold',color=navy)
ax.text(.3,5.66,'Number-conserving monitored work stroke; fixed chronological control sequence',fontsize=10,color=gray)
# main path
box(.35,4.12,1.5,.95,'Hot / cold pair\n$H_h, H_c$\n$|X,Y\\rangle$')
box(2.15,4.12,1.43,.95,'Controlled\n$X_3^{X}$\n$2\\pi/(3g_m)$')
box(3.92,4.12,1.43,.95,'Exchange\n$U_x$\n$x/g$')
box(5.68,4.12,1.43,.95,'Controlled\n$X_3^{-X\\prime}$\n$2\\pi/(3g_m)$')
box(7.45,4.12,1.55,.95,'Bath contact\n$y/\\kappa$\n$\\beta_h,\\beta_c$','#e9f3ec',green)
box(9.33,4.12,1.3,.95,'Next\ncycle')
for a,b in [(1.85,2.15),(3.58,3.92),(5.35,5.68),(7.11,7.45),(9.0,9.33)]:ar(a,4.60,b,4.60)
# register path
box(.35,2.36,1.5,.98,'Blank trit\n$q=(1-2e,e,e)$\n$H_M=0$','#f0eafa',purple)
box(2.15,2.36,1.43,.98,'Add $X$\nmodulo 3','#f0eafa',purple)
box(5.68,2.36,1.43,.98,'Subtract $X\\prime$\n$R=B+J$ (mod 3)','#f0eafa',purple)
box(7.45,2.36,1.55,.98,'Raise gap $E_m$\nthermal SWAP\nlower gap','#f0eafa',purple)
box(9.33,2.36,1.3,.98,'Fresh trit\n$q$','#f0eafa',purple)
for a,b in [(1.85,2.15),(3.58,5.68),(7.11,7.45),(9,9.33)]:ar(a,2.85,b,2.85,purple)
ar(2.86,4.12,2.86,3.34,purple);ar(6.40,4.12,6.40,3.34,purple)
box(7.35,.57,1.75,.95,'Fresh Gibbs ancilla\n$H_A=E_m\\Pi$\n$T_m$','#faeae5',red)
ar(8.22,1.52,8.22,2.36,red,style='<->');ax.text(9.25,1.08,'Outgoing ancilla carries\nrecord, heat and correlations.',va='center',fontsize=9,color=red)
box(.35,.57,6.25,.95,'Serial clock: marking 1 | work | marking 2 | reset | heat stroke\nReset time $2E_m/v_m+\\pi/(2h_m)$; separate work and heat meters.\nNo free external record storage.','#f4f6f8',gray,8.5)
ax.text(.35,.18,'Logical control blueprint, not a fabrication layout. Readout may be sampled from the outgoing register; additional storage is charged separately.',fontsize=8.7,color=gray)
fig.savefig('blueprint_r06.pdf',bbox_inches='tight');plt.close(fig)
