"""Dimensioned design drawing; no measured hardware performance is asserted."""
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse, Rectangle, FancyArrowPatch
from scipy.constants import mu_0
import json
R=.25;N=100;B=50e-6;G=mu_0*N/R*(4/5)**1.5;I=B/G
fig=plt.figure(figsize=(10.5,6.0));ax=fig.add_axes([.035,.16,.50,.73]);ax.set_xlim(-1.52,1.52);ax.set_ylim(-1.2,1.2);ax.set_aspect('equal');ax.axis('off')
colors=['#2276a5','#8b6041','#368064']
for th,col in zip([0,60,120],colors):
    t=np.deg2rad(th);normal=np.array([-np.sin(t),np.cos(t)])
    for s in [-1,1]:
        x,y=s*.45*normal;ax.add_patch(Ellipse((x,y),2.0,.55,angle=th,fill=False,lw=2.4,ec=col))
ax.add_patch(Rectangle((-.12,-.12),.24,.24,fc='#e6e7e9',ec='#263746'));ax.annotate('Oriented sample\n+ optical reporter',(0,0),(-.95,-1.04),arrowprops={'arrowstyle':'->','lw':1},fontsize=9)
ax.annotate('Three orthogonal coil pairs\nR = 250 mm; spacing = R\n100 turns / coil',(.62,.8),(-1.45,1.06),fontsize=9,arrowprops={'arrowstyle':'->','lw':1})
ax.text(.1,-1.08,'Not to scale',fontsize=8,color='#555555')
bx=fig.add_axes([.54,.12,.43,.78]);bx.set_xlim(0,10);bx.set_ylim(0,10);bx.axis('off')
def box(x,y,w,h,t,c='#1b4d67'):
    bx.add_patch(Rectangle((x,y),w,h,fc='white',ec=c,lw=1.3));bx.text(x+w/2,y+h/2,t,ha='center',va='center',fontsize=8.4)
def arr(x,y,xx,yy):bx.add_patch(FancyArrowPatch((x,y),(xx,yy),arrowstyle='-|>',mutation_scale=10,lw=1,color='#435361'))
box(.2,8,4.3,1.25,'Clock / randomized protocol\nT³: 3 drive phases');box(5.4,8,4.3,1.25,'Field mapping / fluxgate\nGaussian error ledger');arr(4.5,8.62,5.4,8.62)
box(.2,5.8,4.3,1.25,'3 bipolar current drivers\n± field; Möbius axial test');arr(2.35,8,2.35,7.05)
box(5.4,5.8,4.3,1.25,'Coils + RF pickup\nSolid-torus winding supports');arr(4.5,6.43,5.4,6.43);arr(7.55,7.05,7.55,8)
box(.2,3.55,4.3,1.25,'Pulsed optical excitation\nmonitor light & temperature');box(5.4,3.55,4.3,1.25,'Calibrated sample chamber\nphotochemistry / sham');arr(4.5,4.17,5.4,4.17);arr(7.55,5.8,7.55,4.8);arr(2.35,5.8,2.35,4.8)
box(5.4,1.3,4.3,1.25,'Optical time tags + product ID\nindependent calibration');arr(7.55,3.55,7.55,2.55)
box(.2,1.3,4.3,1.25,'Blinded analysis\nfull and gated yields');arr(5.4,1.93,4.5,1.93)
fig.text(.04,.95,'R10  |  Geomagnetic spin-chemistry test bench',fontsize=17,fontweight='bold',color='#173345');fig.text(.04,.055,f'Thin-loop center gain: {G*1e6:.3f} µT/A    |    50 µT increment: {I:.6f} A    |    Ambient cancellation, finite-winding correction and volume mapping required.',fontsize=9)
fig.savefig('r10_blueprint.pdf');fig.savefig('r10_blueprint.svg');plt.close(fig)
json.dump({'R_m':R,'N_per_coil':N,'center_gain_T_per_A':G,'increment_50uT_A':I,'status':'ideal thin-loop design, not fabricated or calibrated'},open('r10_blueprint.json','w'),indent=2)
