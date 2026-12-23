#!/usr/bin/env python3
"""Reflow two existing original functional vector schematics for legible QST manuscript figures.
This uses only disclosed content from r21_cd_physical_couplings.pdf and
r18_noisy_verifier_circuit.pdf / r18_section.tex. It draws conceptual diagrams,
not photographs, circuit board layouts, or completed experimental devices.
"""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Circle, PathPatch
from matplotlib.path import Path as MplPath

DEST = Path(__file__).resolve().parent.parent / 'figures'
DEST.mkdir(parents=True, exist_ok=True)
INK='#20354a'; BLUE='#216b80'; TEAL='#317e7c'; RED='#b34845'; AMBER='#a8662e'; PALE='#edf5f5'; PALEBLUE='#eef3fa'; PALEPEACH='#f8efec'; GRAY='#586a7a'
plt.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42,'ps.fonttype':42,'figure.facecolor':'white','savefig.facecolor':'white'})

def new_fig(w,h,xmax=100,ymax=75):
 fig,ax=plt.subplots(figsize=(w,h)); fig.subplots_adjust(left=.012,right=.988,top=.985,bottom=.018)
 ax.set_xlim(0,xmax); ax.set_ylim(0,ymax); ax.set_aspect('auto'); ax.axis('off')
 return fig,ax

def arrows(ax,p1,p2,color=TEAL,scale=14,width=2.0,style='<->',**kwargs):
 ax.add_patch(FancyArrowPatch(p1,p2,arrowstyle=style,mutation_scale=scale,linewidth=width,color=color,shrinkA=0,shrinkB=0,**kwargs))

def label(ax,x,y,text,size=12,bold=False,color=INK,**kw):
 ax.text(x,y,text,ha=kw.pop('ha','center'),va=kw.pop('va','center'),fontsize=size,
         weight='bold' if bold else 'normal',color=color,**kw)

def rounded(ax,x,y,w,h,fc=PALE,edge=INK,lw=1.5,rad=2):
 patch=FancyBboxPatch((x,y),w,h,boxstyle=f'round,pad=0.2,rounding_size={rad}',facecolor=fc,edgecolor=edge,linewidth=lw)
 ax.add_patch(patch)
 return patch

# Figure 7: Hamiltonian and drive channels.
fig,ax=new_fig(9.0,4.1,ymax=65)
label(ax,50,61,'THREE-MODE ACTIVE TRANSFER — REQUIRED COUPLING CHANNELS',size=14,bold=True)
label(ax,50,56.8,'Functional Hamiltonian specification; no optical device or drive circuit has been measured',size=10.5,color=GRAY)
for x,mode,detail,fill,edge in [(16,'A','endpoint',PALE,TEAL),(50,'B','lossy middle',PALEPEACH,RED),(84,'C','endpoint',PALE,TEAL)]:
 ax.add_patch(Circle((x,32),7.8,facecolor=fill,edgecolor=edge,linewidth=2.4))
 label(ax,x,34,mode,16,True)
 label(ax,x,28.9,detail,10,color=GRAY)
arrows(ax,(24.3,32),(41.5,32),TEAL,scale=15,width=2.3)
arrows(ax,(58.5,32),(75.5,32),TEAL,scale=15,width=2.3)
label(ax,33,37.5,r'$g(t)\sin\theta(t)$',size=13,color=BLUE)
label(ax,67,37.5,r'$g(t)\cos\theta(t)$',size=13,color=BLUE)
verts=[(16.3,40.4),(29,54),(71,54),(83.7,40.4)]
curve=MplPath(verts,[MplPath.MOVETO,MplPath.CURVE4,MplPath.CURVE4,MplPath.CURVE4])
ax.add_patch(FancyArrowPatch(path=curve,arrowstyle='<->',color=AMBER,linewidth=2.2,mutation_scale=15))
rounded(ax,30.2,46,39.6,7.2,fc='#fff7e7',edge=AMBER,lw=1.0,rad=1.5)
label(ax,50,49.7,r'Active $A\leftrightarrow C$: $i\dot\theta$ + Hermitian conjugate',size=12,bold=True,color=AMBER)
arrows(ax,(50,24),(50,17),RED,scale=16,width=2.1,style='->')
label(ax,50,14.5,r'$B$ loss/dephasing channel, rate $\kappa_B$',size=11.5,color=RED)
rounded(ax,4,3.3,42,6.8,PALEBLUE,BLUE,lw=1.2)
rounded(ax,54,3.3,42,6.8,PALEBLUE,BLUE,lw=1.2)
label(ax,25,6.8,r'Gaussian / $T^3$ phase and amplitude control',size=10.9,bold=True)
label(ax,75,6.8,r'Endpoint losses limit physical survival',size=10.9,bold=True)
fig.savefig(DEST/'QST_Figure_07_Active_Coupling.pdf',bbox_inches='tight',pad_inches=.05)
fig.savefig(DEST/'QST_Figure_07_Active_Coupling.png',dpi=200,bbox_inches='tight',pad_inches=.05)
plt.close(fig)

# Figure 8: one-fault verifier and exactly scoped two-location enumeration.
fig,ax=new_fig(9.0,5.0,ymax=86)
label(ax,50,82,'FINITE-CIRCUIT PREPARATION, VERIFICATION AND READOUT',size=14,bold=True)
label(ax,50,76.5,'Declared gate-location model; source, fiber, conversion, leakage and classical processing are outside this census',size=10.1,color=GRAY)
label(ax,26,70.3,'Input: 5 physical Bell pairs (ideal in the base certificate)',size=11,bold=True)
arrows(ax,(26,67.8),(26,64.4),GRAY,scale=13,style='->',width=1.8)

def block(x,y,w,h,heading,sub1,sub2,fill,edge):
 rounded(ax,x,y,w,h,fc=fill,edge=edge,lw=1.8,rad=2)
 label(ax,x+w/2,y+h*.72,heading,size=13,bold=True)
 label(ax,x+w/2,y+h*.46,sub1,size=11.7)
 label(ax,x+w/2,y+h*.20,sub2,size=10.8,color=GRAY)
block(5,46,42,18,'FLAGGED PREPARATION','90 locations  |  846 Pauli labels','8 stabilizer checks + 10 data inputs',PALEBLUE,BLUE)
block(55,46,40,18,'VERIFY V1','80 locations  |  816 Pauli labels','8 checks, noisy flag/syndrome records',PALE,TEAL)
block(55,21,40,18,'VERIFY V2','80 locations  |  816 Pauli labels','8 checks, repeat verifier records',PALE,TEAL)
block(5,21,42,18,'LOGICAL BELL ANALYZER','20 locations  |  100 Pauli labels','5 CX + 5 H + 10 readouts',PALEBLUE,BLUE)
arrows(ax,(47.6,55),(54.5,55),INK,scale=14,style='->',width=1.9)
arrows(ax,(75,45.5),(75,39.5),INK,scale=14,style='->',width=1.9)
arrows(ax,(54.5,30),(47.6,30),INK,scale=14,style='->',width=1.9)
label(ax,50,16.3,r'Acceptance: no $V_1/V_2$ flag, and syndrome$(V_1)$ = syndrome$(V_2)$',size=11.5,bold=True,color=BLUE)
label(ax,50,11.8,'All 2,578 nonidentity single-fault Pauli labels are enumerated (declared model).',size=11,color=INK)
label(ax,50,7.5,'Two-location scope: 190 / 36,315 pairs propagated; remaining 36,125 are NOT classified.',size=11,bold=True,color=RED)
label(ax,50,3.5,'Functional circuit diagram only — not a fabricated device or a complete two-fault certificate.',size=10.3,color=GRAY)
fig.savefig(DEST/'QST_Figure_08_Verification_Circuit.pdf',bbox_inches='tight',pad_inches=.05)
fig.savefig(DEST/'QST_Figure_08_Verification_Circuit.png',dpi=200,bbox_inches='tight',pad_inches=.05)
plt.close(fig)
print('Wrote 2 new vector schematics plus PNG previews to',DEST)
