"""Generate an R08 engineering block diagram, not a released wiring drawing."""
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import json
R=Path(__file__).resolve().parent
fig,ax=plt.subplots(figsize=(11.7,8.3));fig.patch.set_facecolor('white');ax.set_xlim(0,12);ax.set_ylim(0,8);ax.axis('off')
blue='#153650';teal='#007f83';grey='#546579'
ax.text(.3,7.7,'ICO R08  |  NUMBER-QUALIFIED SOURCE AND TEST INTERFACE',fontsize=16,color=blue,weight='bold')
ax.text(.3,7.35,'1550 nm • 512 candidate sources / 9-stage balanced selector • functional design only',fontsize=10,color=grey)
def box(x,y,w,h,title,detail,ec=blue):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.06,rounding_size=0.08',facecolor='#f3f6f8',edgecolor=ec,linewidth=1.3))
    ax.text(x+w/2,y+h*.70,title,ha='center',va='center',fontsize=10,weight='bold',color=ec)
    ax.text(x+w/2,y+h*.32,detail,ha='center',va='center',fontsize=8.5,color=blue,linespacing=1.2)
def arr(x1,y1,x2,y2,color=teal,dash=False):
    ax.add_patch(FancyArrowPatch((x1,y1),(x2,y2),arrowstyle='-|>',mutation_scale=12,color=color,linewidth=1.5,linestyle='--' if dash else '-'))
box(.35,5.45,2.35,1.25,'Pair sources ×512','Pump x = 0.011\nSingle Schmidt mode')
box(3.3,5.45,2.15,1.25,'Signal buffers','100 ns example\n20.42 m per route')
box(6.1,5.45,2.15,1.25,'Binary selector','9 stages; t ≥ 0.999\n511 nodes total')
box(9.0,5.45,2.55,1.25,'Qualification plane','Route switch OR HBT\nNo simultaneous bypass')
for a,b in [(2.7,3.3),(5.45,6.1),(8.25,9.0)]:arr(a,6.08,b,6.08)
box(.35,3.45,2.35,1.15,'Idler PNR ×512','Accept exactly one\ne = 0.98 model')
box(3.3,3.45,2.15,1.15,'Arbitration / clock','First valid index\nFixed deadline')
arr(1.53,5.45,1.53,4.6);arr(2.7,4.0,3.3,4.0,grey,True);arr(5.45,4.0,6.6,5.45,grey,True)
box(6.0,3.45,2.3,1.15,'Task mode','Existing R05 switch\n4 output detectors')
box(9.0,3.45,2.55,1.15,'Calibration mode','50:50 HBT splitter\nTwo 98% detectors*')
arr(10.27,5.45,7.15,4.6);arr(10.27,5.45,10.27,4.6)
box(6.0,1.65,2.3,1.05,'Isolated oracle','Private gate settings\nNot visible to bank')
box(9.0,1.65,2.55,1.05,'Trial ledger','All attempts + flags\nNo discarded vacuum')
arr(7.15,2.7,7.15,3.45,grey,True);arr(10.27,3.45,10.27,2.7,grey,True);arr(8.3,4.0,9.0,2.3,grey,True)
ax.text(.35,2.65,'Selected nominal model',fontsize=11,weight='bold',color=blue)
ax.text(.35,2.26,'Single-photon probability  98.1592%\nMultiphoton probability     0.04260%\nWorst-case model score     94.9542%',fontsize=10,va='top',color=blue,linespacing=1.5)
ax.plot([.35,11.55],[1.25,1.25],color='#d4dce4',lw=1)
ax.text(.35,.95,'Solid: optical path     Dashed: trigger / control / records.   *Effective arm efficiency includes splitter.',fontsize=9,color=grey)
ax.text(.35,.58,'Release HOLD: all routes, PNR response, HBT efficiency, isolation, power, coupling and latency require measurement.',fontsize=9,weight='bold',color='#a13b2d')
ax.text(.35,.25,'No manufacturer pinout, PCB, machining or fabrication approval is implied.  R08 • 14 Dec 2026 KST',fontsize=8.5,color=grey)
fig.savefig(R/'source_qualification_r08.pdf',bbox_inches='tight',pad_inches=.12);fig.savefig(R/'source_qualification_r08.png',dpi=160,bbox_inches='tight',pad_inches=.12);fig.savefig(R/'source_qualification_r08.svg',bbox_inches='tight',pad_inches=.12);plt.close(fig)
