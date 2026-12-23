"""Functional (not mask-level) circuit diagram. No geometry/EM extraction implied."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Circle, Rectangle
from pathlib import Path
p=Path(__file__).parent
fig,ax=plt.subplots(figsize=(11.3,6.6));ax.set_xlim(0,12);ax.set_ylim(0,7);ax.axis('off')
blue='#164e63'; gold='#9a3412'; gray='#475569'; black='#172033'
def box(x,y,w,h,txt,edge=blue,fs=9):
 ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.04,rounding_size=.07',fc='white',ec=edge,lw=1.5));ax.text(x+w/2,y+h/2,txt,ha='center',va='center',fontsize=fs,color=black)
def arr(x,y,X,Y,color=blue,style='-',rad=0):
 ax.add_patch(FancyArrowPatch((x,y),(X,Y),arrowstyle='-|>',mutation_scale=11,lw=1.45,color=color,linestyle=style,connectionstyle=f'arc3,rad={rad}'))
ax.text(.3,6.68,'R7 | QD–TFLN functional architecture',fontsize=16,fontweight='bold',color=black)
ax.text(.3,6.35,'Design interface and error-budget diagram · not a fabrication mask',fontsize=10,color=gray)
box(.3,4.4,1.6,1,'QD sources\n+ charge bias');box(2.25,4.4,1.6,1,'Dual-rail\nMZI encoder');box(4.2,4.4,1.65,1,'EO switching\n+ routing');box(6.2,4.4,2.0,1,'Spin–cavity\nconditional reflection');box(8.55,4.4,1.4,1,'Output\nMZI');box(10.3,4.4,1.4,1,'Detector\n+ readout')
for x,X in [(1.9,2.25),(3.85,4.2),(5.85,6.2),(8.2,8.55),(9.95,10.3)]:arr(x,4.9,X,4.9)
box(5.1,2.95,2.5,.75,'Photon-1 memory / delay',blue);arr(7.5,4.4,7.25,3.7);arr(5.3,3.7,5.1,4.4)
box(.35,1.35,2.8,1,'Bias / strain / EO drivers\nRC + limits + calibration',gold);box(3.55,1.35,2.65,1,'Digital sequence controller\n3 reflections; guard + reset',gold);box(6.6,1.35,2.25,1,'Spin drive\n+ initialization',gold);box(9.25,1.35,2.4,1,'Cryogenic thermal stage\nheat + work ledger',gold)
for x,y,X,Y in [(1.2,2.35,1.1,4.4),(2.5,2.35,3.1,4.4),(4.65,2.35,4.9,4.4),(7.72,2.35,7.73,4.4)]:arr(x,y,X,Y,gold,'--')
for x,X in [(3.15,3.55),(6.2,6.6),(8.85,9.25)]:arr(x,1.85,X,1.85,gold,'--')
ax.text(.35,.85,'Optical path',fontsize=9,color=blue);arr(1.5,.92,2.0,.92);ax.text(2.35,.85,'Control / resource interface',fontsize=9,color=gold);arr(4.95,.92,5.5,.92,gold,'--')
ax.text(.35,.36,'Gate port must realize one-sided scattering; a measured traveling-wave ring alone does not establish this.',fontsize=9,color=gray)
fig.savefig(p/'architecture_r7.pdf',bbox_inches='tight');fig.savefig(p/'architecture_r7.svg',bbox_inches='tight');plt.close(fig)
