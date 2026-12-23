"""Conceptual, not foundry-qualified, R10 photonic/readout design sheet."""
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle, Circle, FancyArrowPatch
from pathlib import Path
import json
P=Path(__file__).resolve().parent
D=json.loads((P/'r10_local_checks.json').read_text())
fig=plt.figure(figsize=(11.7,8.3),facecolor='white')
fig.text(.055,.953,'R10  |  LOSS-AWARE QUANTUM PHOTONIC TILE',fontsize=19,weight='bold',color='#14334b')
fig.text(.055,.916,'Functional schematic and vector-mode reference dimensions  /  NOT A FOUNDRY MASK',fontsize=10,color='#465766')
ax=fig.add_axes([.055,.42,.56,.44]);ax.set_xlim(0,10);ax.set_ylim(0,7.4);ax.axis('off')
def block(ax,x,y,w,h,t,c='#e8f1f6',fs=10):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.07',edgecolor='#285d78',facecolor=c,lw=1.3));ax.text(x+w/2,y+h/2,t,ha='center',va='center',fontsize=fs,color='#14334b')
def line(ax,pts,style='-',color='#285d78'):
    ax.plot(*zip(*pts),style,lw=1.4,color=color)
ax.text(0,7.12,'A.  Four-source priority selector',weight='bold',fontsize=12,color='#14334b')
for j in range(4):
    y=5.9-1.5*j;block(ax,.15,y,1.65,.78,f'Emitter {j+1}\n+ storage',fs=9);block(ax,2.05,y,.92,.78,'QND',c='#f4ead7',fs=9)
    line(ax,[(1.8,y+.39),(2.05,y+.39)])
# C and D -> S1; B and S1 -> S2; A and S2 -> S3
for x,y,name in [(4.0,1.9,'S1'),(5.8,3.4,'S2'),(7.6,4.9,'S3')]:block(ax,x,y,.85,.76,name,c='#f4ead7')
for pts in [[(2.97,3.29),(3.5,3.29),(3.5,2.48),(4,2.48)],[(2.97,1.79),(3.2,1.79),(3.2,2.08),(4,2.08)],[(4.85,2.28),(5.35,2.28),(5.35,3.62),(5.8,3.62)],[(2.97,4.79),(5.05,4.79),(5.05,3.94),(5.8,3.94)],[(6.65,3.78),(7.12,3.78),(7.12,5.12),(7.6,5.12)],[(2.97,6.29),(7.05,6.29),(7.05,5.42),(7.6,5.42)],[(8.45,5.28),(9.55,5.28)]]:line(ax,pts)
ax.text(9.57,5.28,'OUT',va='center',fontsize=9,weight='bold');ax.text(0,.45,'Controller reads all flags, selects the shortest ready path, then releases.\nPath depths (1, 2, 3, 3); three ideal binary switches per group.',fontsize=9,color='#465766')
ax=fig.add_axes([.65,.43,.30,.42]);ax.set_xlim(0,6);ax.set_ylim(0,7.4);ax.axis('off');ax.text(0,7.12,'B.  Number-selective Ramsey readout',weight='bold',fontsize=11,color='#14334b')
block(ax,.15,5.4,2.2,.9,'Storage mode a\n0 or 1 photon');block(ax,3.7,5.4,2.1,.9,'Auxiliary qubit\nRamsey probe',c='#f4ead7')
line(ax,[(2.35,5.85),(3.7,5.85)]);ax.text(3.0,6.12,'g, Δ',fontsize=10,ha='center')
for y,t in [(3.95,'Prepare |+⟩'),(2.65,'Two JC pulses + axis rotation'),(1.35,'Pointer POVM')]:block(ax,2.2,y,3.6,.8,t,fs=10)
for y1,y2 in [(5.4,4.75),(3.95,3.45),(2.65,2.15)]:line(ax,[(4.3,y1),(4.3,y2)])
ax.text(.1,.18,'Composite revival: exact ideal number readout.\nReadout loss and physical g, Δ remain open.',fontsize=8.7,color='#465766')
ax=fig.add_axes([.055,.08,.56,.27]);ax.set_xlim(0,10);ax.set_ylim(0,3.7);ax.axis('off');ax.text(0,3.4,'C.  Symmetric vector directional-coupler reference',weight='bold',fontsize=12,color='#14334b')
for y in [1.35,2.05]:ax.add_patch(Rectangle((.35,y),6.2,.38,fc='#80b1c9',ec='#285d78'))
ax.annotate('',xy=(.35,1.04),xytext=(6.55,1.04),arrowprops=dict(arrowstyle='<->',color='#334b5c'));ax.text(3.45,.70,'L = 33.04  (sample-envelope optimum)',ha='center',fontsize=9)
ax.annotate('',xy=(6.75,1.73),xytext=(6.75,2.05),arrowprops=dict(arrowstyle='<->',color='#334b5c'));ax.text(6.98,1.88,'gap 0.16',fontsize=8,va='center')
ax.text(.35,.19,'w=0.42, h=0.30, n=2, air clad; arbitrary reference length unit.\nStraight uniform section only: bends, transitions, absorption and actuation not certified.',fontsize=8.7,color='#465766')
ax=fig.add_axes([.65,.08,.30,.27]);ax.axis('off');ax.text(0,.93,'D.  Four-geometry mapping',weight='bold',fontsize=12,color='#14334b');ax.text(0,.72,'Gaussian  —  photon envelope / noise\nT³  —  bulk reciprocal-cell electronic model\nZ₂  —  even/odd guide supermodes\nSolid torus  —  storage ring return path',fontsize=10,linespacing=1.6,color='#14334b',va='top');ax.text(0,.03,'Z₂ symmetry ≠ physical Möbius holonomy.',fontsize=8.5,color='#465766')
fig.savefig(P/'blueprint_r10.pdf',bbox_inches='tight',pad_inches=.14);fig.savefig(P/'blueprint_r10.png',dpi=180,bbox_inches='tight',pad_inches=.14);plt.close(fig)
