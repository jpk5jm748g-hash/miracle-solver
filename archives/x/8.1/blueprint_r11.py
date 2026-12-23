"""Conceptual device blueprint, normalized public FDTD reference; not a PDK."""
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle,FancyBboxPatch
P=Path(__file__).resolve().parent
L=16.23; lt=2.5; w=.42; h=.30; gap=.10; y0=.9; d=(w+gap)/2
fig=plt.figure(figsize=(11.7,8.3),facecolor='white')
fig.text(.065,.94,'R11  |  FINITE COUPLER AND READOUT INSTRUMENT',fontsize=19,weight='bold',color='#16354c')
fig.text(.065,.90,'Public normalized dielectric test geometry • design schematic, not a fabrication mask',fontsize=10,color='#526778')
ax=fig.add_axes([.08,.60,.84,.24]);ax.set_xlim(-15,15);ax.set_ylim(-2.1,2.1);ax.set_aspect('auto');ax.set_yticks([-0.9,0,.9]);ax.set_xlabel('Longitudinal coordinate (reference length unit)');ax.set_title('A. Finite directional coupler: two approach/exit transitions and four modal ports',loc='left',weight='bold',fontsize=11)
x=np.linspace(-15,15,1000);u=np.clip((abs(x)-L/2)/lt,0,1);yc=d+(y0-d)*(.5-.5*np.cos(np.pi*u))
for sign in [-1,1]:ax.fill_between(x,sign*yc-w/2,sign*yc+w/2,color='#8ab6c8',edgecolor='#28627e',linewidth=.8)
for xp in [-L/2,L/2]:ax.axvline(xp,ls='--',color='#87949c',lw=.8)
ax.annotate('',xy=(-L/2,1.65),xytext=(L/2,1.65),arrowprops=dict(arrowstyle='<->',color='#16354c'));ax.text(0,1.74,'L = 16.23',ha='center',fontsize=10)
ax.text(-14.8,-1.5,'P1 source',fontsize=9);ax.text(-14.8,1.25,'P2',fontsize=9);ax.text(12.3,-1.5,'P3 through',fontsize=9);ax.text(12.3,1.25,'P4 cross',fontsize=9)
ax.spines[['top','right']].set_visible(False)
ax=fig.add_axes([.08,.30,.40,.17]);ax.set_xlim(-1.1,1.1);ax.set_ylim(-.8,.8);ax.set_aspect('equal');ax.set_title('B. Uniform section (air-clad, n = 2)',loc='left',weight='bold',fontsize=11)
for s in [-1,1]:ax.add_patch(Rectangle((s*d-w/2,-h/2),w,h,facecolor='#8ab6c8',edgecolor='#28627e'))
ax.text(0,-.45,'w = 0.42; h = 0.30; gap = 0.10',ha='center',fontsize=9);ax.axis('off')
ax=fig.add_axes([.51,.29,.41,.18]);ax.axis('off');ax.set_title('C. Port observables and remaining interfaces',loc='left',weight='bold',fontsize=11)
ax.text(0,.86,'Reference launch → finite device → through / cross ports\nReflected power and radiation remain separate.\nUniform two-mode length ≠ full-device transfer.\nPML, aperture, mesh and time convergence are required.',va='top',fontsize=10,linespacing=1.55,color='#314b5e')
ax=fig.add_axes([.08,.065,.84,.16]);ax.axis('off');ax.set_title('D. QND readiness instrument and downstream resource ledger',loc='left',weight='bold',fontsize=11)
for i,t in enumerate(['Stored 0/1\nphoton','JC revival 1','Axis rotation\n+ JC revival 2','Pointer POVM\n+ final number','Priority tree\n+ output']):
 x=.01+i*.199;ax.add_patch(FancyBboxPatch((x,.28),.17,.40,boxstyle='round,pad=.01',facecolor='#e9f2f6',edgecolor='#28627e'));ax.text(x+.085,.48,t,ha='center',va='center',fontsize=9)
 if i<4:ax.annotate('',xy=(x+.199,.48),xytext=(x+.17,.48),arrowprops=dict(arrowstyle='->',color='#28627e'))
ax.text(.01,.07,'Flag correctness, actual photon survival, switch loss, and common-mode failures are not interchangeable.',fontsize=9,color='#526778')
fig.savefig(P/'blueprint_r11.pdf');fig.savefig(P/'blueprint_r11.png',dpi=150);plt.close(fig)
