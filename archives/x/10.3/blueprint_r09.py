"""Dimensioned vacuum-gap circuit candidate, not validated CAD or FEM."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Rectangle, FancyBboxPatch, Circle, FancyArrowPatch
P=Path(__file__).resolve().parent
navy='#24394a';blue='#265c91';green='#177568';purple='#78538c';muted='#546778';light='#eef4f6'

def setup(title,sub):
 f,a=plt.subplots(figsize=(11.7,7.8));a.set(xlim=(0,12),ylim=(0,8));a.axis('off');a.text(.2,7.7,title,fontsize=19,color=navy,weight='bold');a.text(.2,7.3,sub,fontsize=10,color=muted);return f,a

def rect(a,x,y,w,h,c,fill='white',lw=1.3):
 a.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.03,rounding_size=.09',ec=c,fc=fill,lw=lw))

def text(a,x,y,s,sz=10,c=navy,ha='center',weight='normal'):
 a.text(x,y,s,fontsize=sz,color=c,ha=ha,va='center',weight=weight)

def line(a,xy,c=navy,lw=1.5,ls='-'):
 a.plot(*zip(*xy),color=c,lw=lw,ls=ls)

def cap(a,x,y,c=purple):
 line(a,[(x-.42,y),(x-.11,y)],c);line(a,[(x+.11,y),(x+.42,y)],c);line(a,[(x-.11,y-.28),(x-.11,y+.28)],c,2);line(a,[(x+.11,y-.28),(x+.11,y+.28)],c,2)

with PdfPages(P/'blueprint_r09.pdf') as pdf:
 f,a=setup('R09 / Galvanically isolated quantum transducer','Circuit-level synthesis and thermal acceptance • 13 December 2026 KST • nominal, not a fabrication release')
 rect(a,.2,2.65,4.65,4.27,blue,'#f3f7fb');rect(a,6.3,2.65,5.5,4.27,green,'#f1f8f6')
 text(a,.45,6.61,'COLD RF ISLAND',11,blue,'left','bold');text(a,6.55,6.61,'WARM OPTICAL / MECHANICAL ISLAND',11,green,'left','bold')
 # Differential electrical schematic: inductor and shunt in parallel, two gap capacitors in loop.
 line(a,[(.95,5.65),(1.55,5.65),(1.55,5.1)],blue);line(a,[(.95,3.48),(1.55,3.48),(1.55,4.0)],blue)
 # vertical inductor drawn as arcs
 import numpy as np
 yy=np.linspace(4,5.1,180);a.plot(1.55+.15*np.sin((yy-4)/1.1*8*np.pi),yy,c=blue,lw=1.5)
 text(a,1.55,5.99,'L = 1.59155 nH',9,blue)
 line(a,[(.95,5.65),(3.35,5.65),(3.35,4.73)],blue);line(a,[(.95,3.48),(3.35,3.48),(3.35,4.4)],blue)
 line(a,[(3.04,4.73),(3.66,4.73)],blue,2);line(a,[(3.04,4.4),(3.66,4.4)],blue,2);text(a,3.35,4.1,'Cₛ = 636.618 fF',9,blue)
 line(a,[(3.35,5.65),(5.07,5.65)],blue);line(a,[(3.35,3.48),(5.07,3.48)],blue)
 cap(a,5.49,5.65);cap(a,5.49,3.48);text(a,5.49,6.14,'Cgap',9,purple);text(a,5.49,3.01,'Cgap',9,purple)
 line(a,[(5.91,5.65),(7.35,5.65),(7.35,5.12)],green);line(a,[(5.91,3.48),(7.35,3.48),(7.35,4.05)],green)
 rect(a,6.58,4.05,1.54,1.07,purple,'white');text(a,7.35,4.73,'AlN plate',10,purple,weight='bold');text(a,7.35,4.4,'5 GHz',10)
 text(a,7.35,5.99,'Cₚ ≈ 73.84 aF',9,purple);text(a,7.35,3.06,'d = 1.139113 µm',9,purple)
 for xx in (9.15,10.62):a.add_patch(Circle((xx,4.58),.58,ec=green,fc='none',lw=5))
 line(a,[(8.13,4.58),(8.54,4.58)],purple,2);line(a,[(9.75,4.58),(10.02,4.58)],green,1.8,':')
 text(a,9.87,5.65,'1550 nm doublet',10,green,weight='bold');text(a,9.87,3.55,'J / 2π = 2.5 GHz target',9,green)
 text(a,5.49,4.75,'No solid\nbridge',9,purple);text(a,5.49,4.16,'3.6015 aF\neach gap',9,purple)
 rect(a,.2,.58,11.6,1.7,navy,light)
 text(a,.47,2.02,'Thermal and circuit acceptance',11,navy,'left','bold')
 text(a,.47,1.62,'20 mK sink • cold RF ≤ 20.01191 mK • warm island ≤ 100.07199 mK • projected Gₑ / 2π = 150 kHz',10,navy,'left')
 text(a,.47,1.22,'One ideal differential bosonic heat channel ≤ 4.550 fW; remaining cold heat allowance ≈ 4.360 fW.',10,navy,'left')
 text(a,.47,.85,'Actual stray modes, radiation, fringing, thermal contacts and optical overlap are NOT certified.',10,muted,'left')
 pdf.savefig(f,bbox_inches='tight');plt.close(f)
 f,a=setup('R09 / Dimensioned layout starting point','Non-scale overview and enlarged capacitor cross-section • selected starting dimensions, not solved 3D fields')
 rect(a,.2,3.2,5.55,3.65,blue,'#f3f7fb');text(a,.45,6.56,'A  /  Top view of separate islands',11,blue,'left','bold')
 a.add_patch(Rectangle((.6,3.65),2.1,2.46,fc='#dbe9f7',ec=blue,lw=1.3));a.add_patch(Rectangle((3.1,3.65),2.25,2.46,fc='#dcefe8',ec=green,lw=1.3))
 text(a,1.65,5.81,'Cold LC',10,blue);text(a,4.22,5.81,'Warm device',10,green)
 for yy in (4.2,5.13):
  a.add_patch(Rectangle((2.35,yy),.36,.25,fc=blue,ec=blue));a.add_patch(Rectangle((3.09,yy),.36,.25,fc=purple,ec=purple));line(a,[(2.71,yy+.125),(3.09,yy+.125)],purple,1,':')
 text(a,2.9,4.82,'2 gaps',8,purple);text(a,1.64,3.95,'1.592 nH\n636.618 fF',9);text(a,4.22,4.06,'AlN 1 × 1 µm²\nplate reference',9)
 for xx in (3.9,4.65):a.add_patch(Circle((xx,4.93),.31,ec=green,fc='none',lw=3.2))
 rect(a,6.02,3.2,5.78,3.65,purple,'#fbf7fc');text(a,6.28,6.56,'B  /  One vacuum-gap section (enlarged)',11,purple,'left','bold')
 a.add_patch(Rectangle((6.65,4.25),1.5,1.75,fc='#bed6ef',ec=blue,lw=1.2));a.add_patch(Rectangle((9.75,4.25),1.5,1.75,fc='#dbeade',ec=green,lw=1.2));a.add_patch(Rectangle((8.02,4.65),.25,.95,fc=blue,ec=blue));a.add_patch(Rectangle((9.63,4.65),.25,.95,fc=purple,ec=purple))
 a.add_patch(FancyArrowPatch((8.27,5.12),(9.63,5.12),arrowstyle='<->',mutation_scale=14,color=purple,lw=1.6));text(a,8.95,5.43,'100 nm',10,purple,weight='bold');text(a,7.4,4.0,'Cold pad',9,blue);text(a,10.5,4.0,'Warm pad',9,green)
 text(a,8.95,3.52,'Ideal pad side 201.7 nm; fringing cannot be neglected.',9,purple)
 rect(a,.2,.42,11.6,2.4,navy,light);text(a,.45,2.57,'Required finite-device checks before releasing a mask',11,navy,'left','bold')
 text(a,.45,2.14,'1. Extract the full differential capacitance matrix, stray ports, surface participation and RF loss.',10,navy,'left')
 text(a,.45,1.74,'2. Solve common 3D Maxwell–piezoelastic modes, including optical splitting and both normalized overlaps.',10,navy,'left')
 text(a,.45,1.34,'3. Certify thermal contacts, near-field radiation and extra heat paths against the 4.360 fW allowance.',10,navy,'left')
 text(a,.45,.94,'4. Validate cryogenic material tensors, process tolerances and retuning. No FEM run or material certification.',10,navy,'left')
 pdf.savefig(f,bbox_inches='tight');plt.close(f)
