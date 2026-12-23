"""Vector logical circuit and regenerative-buffer blueprint (not a layout mask)."""
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle
import json
P=Path(__file__).parent
fig,ax=plt.subplots(figsize=(12,7.3));ax.set_xlim(0,12);ax.set_ylim(0,7.3);ax.axis('off')
ink='#182a3b';blue='#dceaf5';green='#e0efe5';gold='#fff0d5';grey='#eef0f2';red='#a4463f'
def box(x,y,w,h,title,lines='',fc=grey,fs=10):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.045,rounding_size=.10',facecolor=fc,edgecolor=ink,linewidth=1.15));ax.text(x+w/2,y+h-.17,title,ha='center',va='top',fontsize=fs,fontweight='bold',color=ink)
    if lines:ax.text(x+w/2,y+h-.46,lines,ha='center',va='top',fontsize=fs-1,color=ink,linespacing=1.35)
def arrow(x,y,X,Y,label=None,color=ink):
    ax.add_patch(FancyArrowPatch((x,y),(X,Y),arrowstyle='-|>',mutation_scale=13,color=color,linewidth=1.25,shrinkA=2,shrinkB=2));
    if label:ax.text((x+X)/2,(y+Y)/2+.13,label,ha='center',va='bottom',fontsize=8.3,color=color)
ax.text(.25,7.03,'QTUR R07 | Regenerative exchange engine',fontsize=17,fontweight='bold',color=ink)
ax.text(.25,6.70,'Logical circuit / finite-cell dilation / normalized resource specification',fontsize=10,color=ink)
# stages top row
stages=[(.25,2.14,'01  MARK + SWAP',r'$C_{X_3},\ U_x,\ C_{X_3}^{-1}$'+'\n'+r'$g_m=10,\ g=1$'),(2.63,1.92,'02  DEPHASE',r'$D_3$ phase cell'+'\n'+r'$g_d=20$'),(4.79,2.14,'03  MEMORY REFRESH',r'$0\to E_m\to0$'+'\n'+r'$U_{\pi/2-w},\ h_m=5$'),(7.17,2.14,'04  HOT / COLD',r'$U_{\arccos e^{-y/2}}$'+'\n'+r'$h_h,h_c\leq5$'),(9.55,2.20,'05  RETURN',r'Working pair + $M$'+'\n'+'stationary marginal')]
for x,w,t,sub in stages:box(x,5.08,w,1.18,t,sub,blue,9.5)
for i in range(len(stages)-1):arrow(stages[i][0]+stages[i][1],5.67,stages[i+1][0],5.67)
ax.text(.27,4.77,r'$\epsilon_h=2E_0,\ \epsilon_c=E_0,\ \beta_h\epsilon_h=0.5,\ \beta_c\epsilon_c=2,\ k_BT_m=0.02E_0$',fontsize=10,color=ink)
# bank area
box(.25,3.16,3.50,1.25,'Bank A | four cells',r'$H(2), C(2), M(3), D(3)$'+'\nActive on even cycles',green,11)
box(.25,1.52,3.50,1.25,'Bank B | four cells',r'$H(2), C(2), M(3), D(3)$'+'\nActive on odd cycles',green,11)
box(4.25,3.16,3.65,1.25,'Working system (12 states)','Uses one bank; then releases it\n'+r'$Q_h=0.431004E_0$'+' from hot cell',blue,11)
box(4.25,1.52,3.65,1.25,'Parallel regeneration SWAPs',r'$t_{\rm reg}=\pi/10=0.314159t_u$'+'\nIndependent caps; idle bank',gold,11)
box(8.40,3.16,3.35,1.25,'External Gibbs carriers','Hot / cold / memory / phase\nFresh, independent; not free energy',grey,10.5)
box(8.40,1.52,3.35,1.25,'Outgoing bath carriers',r'$Q_c=0.215502E_0,\ Q_m=0.034862E_0$'+'\nHeat + transferred correlations',gold,10.5)
arrow(3.75,3.79,4.25,3.79);arrow(3.75,2.14,4.25,2.14);arrow(8.40,3.4,7.90,2.48);arrow(7.90,2.14,8.40,2.14);arrow(6.1,3.16,6.1,2.77)
ax.text(.27,1.18,r'Certified candidate: $x=1.45156445,\ y=2.47189103,\ w=0.00790856,\ E_m=0.091762E_0,\ T=4.946674t_u$.',fontsize=10,color=ink)
ax.text(.27,.88,r'Four geometries: Gaussian (covariance/CLT)   $\mathbb{T}^3$ (phase lift)   Möbius (reversal involution)   Solid torus (cyclic bank schedule)',fontsize=9.5,color=ink)
ax.text(.27,.49,'Boundary: internal cells regenerate exactly; external finite carriers are consumed. Persistent external recording and nonideal drivers require additional costs.',fontsize=9,color=red)
ax.text(.27,.20,'All gates and caps specify an ideal interaction-picture circuit. No fabricated device, measured performance, or perpetual closed-bath operation is asserted.',fontsize=8.5,color=ink)
fig.savefig(P/'blueprint_r07.pdf',bbox_inches='tight',pad_inches=.12);plt.close(fig)
