"""Functional energy-ledger update, not a fabrication or electrical wiring drawing."""
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
P=Path(__file__).resolve().parent
fig=plt.figure(figsize=(8.27,11.69),facecolor='white');ax=fig.add_axes([0,0,1,1]);ax.set_xlim(0,100);ax.set_ylim(0,141);ax.axis('off')
blue='#18364b'; teal='#147d81'; grey='#51616d'
ax.text(8,131,'SFQED / V11',fontsize=11,color=teal,weight='bold');ax.text(8,125,'Energy-return architecture',fontsize=21,color=blue,weight='bold');ax.text(8,120,'Functional interfaces • finite-buffer verification',fontsize=11,color=grey)
def box(x,y,w,h,title,subtitle,fc='#edf4f5'):
 ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.5,rounding_size=1.5',fc=fc,ec=blue,lw=1));ax.text(x+w/2,y+h*.66,title,ha='center',va='center',fontsize=10.5,weight='bold',color=blue);ax.text(x+w/2,y+h*.30,subtitle,ha='center',va='center',fontsize=8.5,color=grey)
def arr(x,y,X,Y,color=blue):ax.add_patch(FancyArrowPatch((x,y),(X,Y),arrowstyle='-|>',mutation_scale=13,lw=1.5,color=color))
box(8,99,32,13,'Wall supply','Purchased energy G')
box(59,99,33,13,'Return buffer','State s, capacity C')
box(34,77,32,13,'Source-port ledger','Demand d / usable return r')
box(30,55,40,13,'Interaction / collection','Retain V9 modules S1–S9')
box(8,31,38,13,'Independent accounting','Spill, final state, auxiliary load')
box(55,31,37,13,'Validation gates','Loss, transport, protection')
arr(24,99,40,90);arr(76,99,60,90,teal);arr(66,84,88,84,teal);arr(88,84,88,99,teal)
ax.text(76,81,'return',fontsize=8,color=teal,ha='center');ax.text(70,95,'discharge',fontsize=8,color=teal,ha='center')
arr(50,77,50,68);arr(40,55,27,44);arr(60,55,74,44)
ax.text(8,24,'Chronological routing law',fontsize=12,weight='bold',color=blue)
ax.text(8,20,'Demand: discharge min(s, d, D); purchase the balance.',fontsize=9.5,color=grey)
ax.text(8,16,'Return: store min(C − s, r, Q); record all spill and terminal storage.',fontsize=9.5,color=grey)
ax.text(8,11,'Model units only. No circuit ratings, optical specifications or facility approval.',fontsize=9,color=grey)
ax.text(8,6,'Four-geometry context: Gaussian current evaluation • T³ • sign holonomy • solid-torus flux',fontsize=8,color=grey)
fig.savefig(P/'v11_buffer_blueprint.pdf');fig.savefig(P/'v11_buffer_blueprint.png',dpi=150);plt.close(fig)
