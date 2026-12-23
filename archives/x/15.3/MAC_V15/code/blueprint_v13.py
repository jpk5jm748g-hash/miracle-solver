from pathlib import Path
import json, numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle, FancyArrowPatch
from matplotlib.backends.backend_pdf import PdfPages
R=Path(__file__).resolve().parents[1]; d=json.loads((R/'data/design_v13.json').read_text())
plt.rcParams.update({'font.size':9,'font.family':'DejaVu Sans'})
blue='#16496c'; orange='#a34b1d'; grey='#364152'
def page(title, subtitle):
 f=plt.figure(figsize=(8.27,11.69)); f.text(.08,.95,title,fontsize=17,weight='bold',color=blue);f.text(.08,.92,subtitle,fontsize=9,color=grey);f.text(.08,.04,'MAC V13  |  computational reference  |  NOT FOR FABRICATION OR OPERATION',fontsize=8,color=orange);return f
def box(ax,x,y,w,h,t,fc='#edf4f8'):
 ax.add_patch(Rectangle((x,y),w,h,facecolor=fc,edgecolor=blue,lw=1.2));ax.text(x+w/2,y+h/2,t,ha='center',va='center',fontsize=8.5,wrap=True)
def arrow(ax,a,b,col=blue):ax.add_patch(FancyArrowPatch(a,b,arrowstyle='-|>',mutation_scale=10,color=col,lw=1.1))
with PdfPages(R/'figures/reactor_blueprint_v13.pdf') as pdf:
 f=page('01 / Toroidal geometry','Plan and axial section  •  nominal numerical dimensions in mm')
 ax=f.add_axes([.12,.47,.76,.40]);ax.set_aspect('equal');ax.set(xlim=(-120,120),ylim=(-105,105));ax.axis('off')
 ax.add_patch(Circle((0,0),100,fill=False,ls='--',ec=grey));ax.add_patch(Circle((0,0),52.5,fc='#dbe7ee',ec=blue));ax.add_patch(Circle((0,0),47.5,fc='white',ec=blue));ax.add_patch(Circle((0,0),50,fill=False,ls=':',ec=blue));
 for a in [0,120,240]:
  t=np.deg2rad(a); x,y=50*np.cos(t),50*np.sin(t);ax.plot(x,y,'o',color=orange,ms=7);ax.text(1.3*x,1.3*y,'A'+str(a//120+1),ha='center',va='center')
 t=np.linspace(0,np.pi/2,50);ax.plot(50*np.cos(t),50*np.sin(t),color='#8049ad',lw=5,alpha=.75);t=np.linspace(np.pi,2*np.pi,100);ax.plot(50*np.cos(t),50*np.sin(t),color='#187657',lw=4,alpha=.75)
 arrow(ax,(-22,45),(-36,35));ax.text(0,0,'R = 50\nID = 3\nnominal OD = 5',ha='center',va='center');ax.text(0,-92,'Dashed circle: coil mean radius 100',ha='center',fontsize=8)
 ax=f.add_axes([.12,.17,.76,.25]);ax.set(xlim=(-120,120),ylim=(-75,75));ax.set_aspect('equal');ax.axis('off')
 for z in [-50,50]:
  for x in [-100,100]:ax.add_patch(Rectangle((x-7.5,z-7.5),15,15,fc='#c27a45',ec=grey))
 for x in [-50,50]:ax.add_patch(Circle((x,0),2.5,fc='#dbe7ee',ec=blue));ax.add_patch(Circle((x,0),1.5,fc='white',ec=blue))
 ax.plot([0,0],[-67,67],ls='--',c=grey);ax.annotate('',xy=(15,50),xytext=(15,-50),arrowprops={'arrowstyle':'<->'});ax.text(21,14,'100 separation',va='center');ax.text(-100,64,'10 x 10 turns',ha='center');ax.text(0,-70,'Axial section; coil envelope and fluid lumen only',ha='center',fontsize=8)
 f.text(.09,.11,'Purple: optical zone. Green: protected recovery zone. Orange: three acoustic sources.\nWall thickness is a geometry placeholder; no material strength or joint rating assigned.',fontsize=9,color=grey);pdf.savefig(f);plt.close(f)
 f=page('02 / Process and measurement','Segregated inventory, energy and independent inhibition paths')
 ax=f.add_axes([.07,.14,.86,.74]);ax.set(xlim=(0,10),ylim=(0,12));ax.axis('off')
 for x,y,w,h,t in [(0.4,9.7,4,1.2,'Closed loop inventory\nparent + vulnerable product'),(5.6,9.7,4,1.2,'Protected collection\nrecovered target / loss assays'),(.4,7.2,4,1.4,'Optical zone\n313 nm model, photon accounting'),(5.6,7.2,4,1.4,'Hydraulic return\nflow and temperature measurement'),(.4,4.5,4,1.4,'Magnetic / acoustic excitation\nfield and pressure calibration'),(5.6,4.5,4,1.4,'Jacket and heat accounting\nindependent energy meters'),(.4,1.8,4,1.4,'Controller / data historian\nstate estimates, reference only'),(5.6,1.8,4,1.4,'Independent inhibit\nqualified gas / leak / pressure / UV')]:box(ax,x,y,w,h,t)
 for a,b in [((2.4,9.7),(2.4,8.6)),((4.4,7.9),(5.6,7.9)),((7.6,8.6),(7.6,9.7)),((9.6,7.8),(9.6,9.7)),((2.4,5.9),(2.4,7.2)),((7.6,5.9),(7.6,7.2)),((2.4,3.2),(2.4,4.5)),((5.6,2.5),(4.4,2.5))]:arrow(ax,a,b)
 ax.text(5,.7,'Gas and byproducts require separate verified accounting.\nNo actual recovery membrane, pressure relief or explosion rating selected.',ha='center',color=orange,fontsize=9)
 pdf.savefig(f);plt.close(f)
 f=page('03 / Electrical equivalent','Low-voltage simulation netlist and safety command model; not a wired circuit')
 ax=f.add_axes([.07,.13,.86,.75]);ax.set(xlim=(0,10),ylim=(0,12));ax.axis('off')
 box(ax,.4,9.8,2.6,1.2,'12 V model bus');box(ax,3.7,9.8,2.6,1.2,'Bounded PI\n0–12 V');box(ax,7,9.8,2.6,1.2,'Series coil pair\nR(T), L');arrow(ax,(3,10.4),(3.7,10.4));arrow(ax,(6.3,10.4),(7,10.4))
 box(ax,7,7.4,2.6,1.2,'Current + coil T\nideal sensors');arrow(ax,(8.3,9.8),(8.3,8.6));arrow(ax,(7,8),(5,9.8))
 box(ax,.4,7.4,2.6,1.2,'Independent permissives\nflow, overcurrent, T, leak');box(ax,3.7,7.4,2.6,1.2,'Latched inhibit\nmanual reset model','#fff1e4');arrow(ax,(3,8),(3.7,8));arrow(ax,(5,8.6),(5,9.8),orange)
 box(ax,.4,4.8,4.2,1.3,'Optical and acoustic enable\nseparate isolated actuator interfaces');box(ax,5.4,4.8,4.2,1.3,'Pump and jacket energy ledger\nretain safe-state policy after trip');arrow(ax,(5,7.4),(2.5,6.1),orange)
 ax.text(.4,3.7,'Equivalent model: L dI/dt = Vcmd − R(T) I.\nInhibit forces Vcmd = 0 in a defined resistive discharge path.\nIndependent protection timing must be separately verified.',va='top',fontsize=9)
 ax.text(.4,1.7,'Design inputs: 100 turns/coil, 1.0 mm² copper area,\n1.5 mm winding pitch, 2 A model ceiling.\nRequired independent inhibit latency: <= 40 us in the assumed box.\nNo rated hardware, safety integrity or compliance established.',va='top',color=grey,fontsize=9)
 pdf.savefig(f);plt.close(f)
