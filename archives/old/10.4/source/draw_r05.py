#!/usr/bin/env python3
"""Technical block schematic and mathematical certificate plots (not fabrication drawings)."""
import json
import math
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib.ticker import ScalarFormatter

ROOT=Path(__file__).resolve().parent.parent
figdir=ROOT/'figures'
data=json.loads((ROOT/'data'/'results_r05.json').read_text())
rows=data['rows']

f,ax=plt.subplots(figsize=(14,7.5))
ax.set_xlim(0,14)
ax.set_ylim(0,7.5)
ax.axis('off')

def rect(x,y,w,h,label,shade='0.95',font=11):
    r=FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.08,rounding_size=0.1',linewidth=1.1,edgecolor='0.25',facecolor=shade)
    ax.add_patch(r);ax.text(x+w/2,y+h/2,label,va='center',ha='center',fontsize=font)

def arrow(x1,y1,x2,y2,label=None):
    ax.add_patch(FancyArrowPatch((x1,y1),(x2,y2),arrowstyle='->',mutation_scale=13,lw=1.5,color='0.2'))
    if label:ax.text((x1+x2)/2,(y1+y2)/2+.13,label,ha='center',fontsize=9)

ax.text(7,7.1,'R05 four-geometry photonic repeater and noisy-syndrome architecture',ha='center',fontsize=16,fontweight='bold')
rect(.35,5.6,2.1,1.0,'Gaussian pilots\nWiener phase filter', '0.9')
rect(3,5.6,2.2,1.0,'3 microring loops\n$S^1\\times D^2$ / SiN')
rect(5.85,5.6,2.2,1.0,'$T^3$ phase actuators\n$\\theta_1,\\theta_2,\\theta_3$')
rect(8.7,5.6,2.3,1.0,'Rail-crossing echo\n$DSD=abS$')
rect(11.65,5.6,1.9,1.0,'Fiber link\n$\\ell\\leq25$ km')
for a,b in [(2.45,3),(5.2,5.85),(8.05,8.7),(11,11.65)]:arrow(a,6.1,b,6.1)
rect(.45,3.75,3.2,1.05,'Memory A / memory B\nnon-superconducting platform', '0.94')
rect(4.15,3.75,3.15,1.05,'Encoded transversal Bell\nreadout + Pauli frame', '0.94')
rect(7.8,3.75,2.55,1.05,'Space-time syndrome\n$X$, $Z$ matching graphs', '0.94')
rect(10.85,3.75,2.55,1.05,'Classical minimum-\nweight decoder', '0.94')
for a,b in [(3.65,4.15),(7.3,7.8),(10.35,10.85)]:arrow(a,4.26,b,4.26)
arrow(12.65,5.6,12.65,4.8)
arrow(1.3,5.6,1.3,4.8)
rect(.85,1.45,3.2,1.25,'Local control electronics\n100 us *assumed* syndrome period\nPauli-frame randomized compilation')
rect(5,1.45,3.3,1.25,'Microscopic fault witness\n$g=4, w=1, r=10^{-4}$ (target)')
rect(9.25,1.45,3.8,1.25,'Logical syndrome theorem\n$p_{\\rm eff}<0.01$ / $P_L\\leq Ce^{-ad}$')
arrow(4.05,2.05,5,2.05)
arrow(8.3,2.05,9.25,2.05)
arrow(12.65,3.75,12.65,2.7)
ax.text(7,.6,'Gray blocks = planned hardware roles; ALL fault-map and rate constants are hypothetical, not tested.',fontsize=10,ha='center')
f.tight_layout()
f.savefig(figdir/'four_tool_fault_tolerant_circuit_r05.png',dpi=180)
f.savefig(figdir/'four_tool_fault_tolerant_circuit_r05.pdf')
plt.close(f)

f,axes=plt.subplots(1,2,figsize=(12,4.65))
x=[r['distance_km'] for r in rows]
d=[r['code_distance_odd'] for r in rows]
pe=[r['all_memory_blocks_logical_error_bound'] for r in rows]
axes[0].semilogx(x,d,'o-',linewidth=1.7)
axes[0].set_xlabel('distance (km)')
axes[0].set_ylabel('minimum odd code distance d')
axes[0].set_title('Whole-batch memory budget (synthetic)')
axes[0].grid(True,alpha=.3)
axes[1].semilogx(x,pe,'o-',linewidth=1.7,label='Union bound, all memory blocks')
axes[1].axhline(.005,linestyle='--',linewidth=1.4,label='Declared total budget')
axes[1].set_xlabel('distance (km)')
axes[1].set_ylabel('Upper bound on any memory logical error')
axes[1].set_ylim(0,.006)
axes[1].set_title('Includes all attempted-mode memories')
axes[1].grid(True,alpha=.3)
axes[1].legend(fontsize=9)
f.tight_layout()
f.savefig(figdir/'r05_distance_certificates.png',dpi=180)
f.savefig(figdir/'r05_distance_certificates.pdf')
plt.close(f)

f,ax=plt.subplots(figsize=(8,4.7))
rr=[10**(-k/200) for k in range(400,1201)]   # 1e-2 to 1e-6
base=data['parameters']['p_effective_component_upper']['memory']+data['parameters']['p_effective_component_upper']['gaussian']
for w in [1,2,3]:
    yy=[4*x**(1/w)+base for x in rr]
    ax.loglog(rr,yy,label=f'fault fanout w={w}; cone g=4')
ax.axhline(.01,linestyle='--',label='Proved sufficient path threshold p=0.01')
ax.plot([1e-4],[4*1e-4+base],marker='o',markersize=7,label='R05 example (only if w=1)')
ax.set(xlabel='Physical location fault probability r',ylabel='Effective stochastic edge parameter upper bound',
       title='Fanout sensitivity: conditional microscopic-to-edge map')
ax.grid(True,which='both',alpha=.25)
ax.legend(fontsize=9)
f.tight_layout()
f.savefig(figdir/'r05_fanout_threshold.png',dpi=180)
f.savefig(figdir/'r05_fanout_threshold.pdf')
plt.close(f)
print('R05 three new graphics written, figures preserved from R01-R04.')
