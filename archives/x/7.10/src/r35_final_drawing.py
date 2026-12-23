import json,math
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Wedge,Rectangle,Circle,Arc
root=Path(__file__).resolve().parents[1];r=json.loads((root/'results/r35_cad.json').read_text());d=r['design'];end=r['terminal_end_z_mm'][0];anc=r['anchor_z_mm'][0];h=end-30;rod=d['lead_radius_m']*1000
fig,axs=plt.subplots(1,2,figsize=(11.4,6.3),gridspec_kw={'width_ratios':[1,1.25]});a,b=axs
for ax in axs:ax.set_aspect('equal');ax.axis('off')
a.set_xlim(-42,42);a.set_ylim(-147,147)
for ro,ri,c in [(26,14,'#334155'),(25.5,14.5,'#D9B56E'),(25,15,'#65A4BB')]:a.add_patch(Wedge((0,0),ro,0,360,width=ro-ri,facecolor=c,edgecolor='white',lw=.4))
for s in [-1,1]:
 phi=90 if s>0 else 270;a.add_patch(Wedge((0,0),26,phi-30,phi+30,width=.5,facecolor='white'));a.add_patch(Wedge((0,0),26,phi-15,phi+15,width=.5,facecolor='#B45309'))
 def rect(x,y,w,hh,c):a.add_patch(Rectangle((x,y if s>0 else -y-hh),w,hh,facecolor=c,edgecolor='#334155',lw=.4))
 rect(-1.5,25.55,3,4.45,'#B45309');rect(-5,30,10,h,'#B45309');rect(-rod,end,2*rod,100,'#65A4BB');rect(-35,anc,70,2,'#334155');rect(-2,anc,4,2,'white')
 for xx in [-3.5,3.5]:rect(xx-math.sqrt(1/math.pi),end,2*math.sqrt(1/math.pi),anc-end,'#D9B56E')
for x in [-35,32]:a.add_patch(Rectangle((x,-anc-2),3,2*(anc+2),facecolor='#334155'))
for x in [-33,25.5]:a.add_patch(Rectangle((x,-1.5),7.5,3,facecolor='#334155'))
a.annotate('',xy=(-35,-51),xytext=(35,-51),arrowprops={'arrowstyle':'<->','lw':.8});a.text(0,-57,'70 mm frame',ha='center',fontsize=8);a.text(0,143,'A. Full axial elevation',ha='center',fontsize=10,weight='bold');a.text(7,90,'100 mm lead',fontsize=8,rotation=90,va='center');a.text(0,-143,'Nominal span %.2f mm'%(2*(end+100)),ha='center',fontsize=8)
b.set_xlim(-38,45);b.set_ylim(-21,58);b.text(3,56,'B. Body / terminal detail',ha='center',fontsize=10,weight='bold')
for ro,ri,c in [(26,14,'#334155'),(25.5,14.5,'#D9B56E'),(25,15,'#65A4BB')]:b.add_patch(Wedge((0,0),ro,0,180,width=ro-ri,facecolor=c,edgecolor='white',lw=.5))
b.add_patch(Wedge((0,0),26,60,120,width=.5,facecolor='white'));b.add_patch(Wedge((0,0),26,75,105,width=.5,facecolor='#B45309'))
for x,y,w,hh,c in [(-1.5,25.55,3,4.45,'#B45309'),(-5,30,10,h,'#B45309'),(-rod,end,2*rod,17,'#65A4BB'),(-35,anc,70,2,'#334155'),(-2,anc,4,2,'white')]:b.add_patch(Rectangle((x,y),w,hh,facecolor=c,edgecolor='#334155',lw=.4))
for x in [-3.5,3.5]:b.add_patch(Rectangle((x-math.sqrt(1/math.pi),end),2*math.sqrt(1/math.pi),anc-end,facecolor='#D9B56E',edgecolor='black',lw=.4))
b.annotate('5.000 g terminal',xy=(4,32.5),xytext=(12,31),arrowprops={'arrowstyle':'->','lw':.8},fontsize=8);b.annotate('Two spring rods\nL = %.3f mm'%(1000*d['spring_length_m'][0]),xy=(3.5,38),xytext=(13,37),arrowprops={'arrowstyle':'->','lw':.8},fontsize=8);b.annotate('Lead diameter %.3f mm'%(2*rod),xy=(0,48),xytext=(9,49),arrowprops={'arrowstyle':'->','lw':.8},fontsize=8);b.annotate('Pad / free window',xy=(4,25.7),xytext=(10,19),arrowprops={'arrowstyle':'->','lw':.8},fontsize=8)
b.annotate('',xy=(-20,0),xytext=(0,0),arrowprops={'arrowstyle':'<->','lw':.8});b.text(-10,-3,'R = 20 mm',ha='center',fontsize=8);b.text(0,-9,'Body section Ø10 mm · sleeve 0.5 mm · shell 0.5 mm',ha='center',fontsize=8);b.text(0,-14,'Ground frame assumed rigid in FE; ideal bonded pad and sleeve',ha='center',fontsize=8)
fig.text(.5,.02,'R35  |  Nominal engineering drawing, not a released fabrication or material qualification drawing  |  dimensions in mm',ha='center',fontsize=9);fig.tight_layout(rect=[0,.05,1,1]);fig.savefig(root/'figures/r35_final_drawing.pdf',bbox_inches='tight');fig.savefig(root/'cad/R35_final_drawing.png',dpi=180,bbox_inches='tight')
