#!/usr/bin/env python3
"""R17 diagrams: mathematical circuit, not a fabricated device. Mr.K."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
P=Path(__file__).resolve().parents[1]/'figures'
P.mkdir(parents=True,exist_ok=True)

fig,ax=plt.subplots(figsize=(12.2,4.0))
ax.set(xlim=(0,12.2),ylim=(0,4.0));ax.axis('off')
labels=[('5 physical Bell pairs\n4-tool photonic interface',.2),
        ('8 flagged stabilizer checks\nA and B: 4 checks each',3.2),
        ('Post-fault full syndrome\n8 verified classical bits',6.35),
        ('Lookup + Pauli frames\n1 encoded Bell pair',9.5)]
widths=[2.65,2.75,2.75,2.55]
for (label,x),w in zip(labels,widths):
    ax.add_patch(FancyBboxPatch((x,1.75),w,1.1,boxstyle='round,pad=.09',edgecolor='0.23',facecolor='0.94',linewidth=1.35))
    ax.text(x+w/2,2.31,label,ha='center',va='center',fontsize=10,fontweight='bold')
for k in range(3):
    x=labels[k][1]+widths[k]
    y=2.3
    ax.add_patch(FancyArrowPatch((x+.15,y),(labels[k+1][1]-.18,y),arrowstyle='-|>', mutation_scale=16, lw=1.5))
ax.text(4.53,3.44,'48 two-qubit gates + 32 ancilla SPAM + 10 data inputs = 90 locations',
        ha='center',fontsize=10)
ax.text(4.53,3.08,'846 single-Pauli fault labels; 0 coset ambiguities with final syndrome',
        ha='center',fontsize=10)
ax.text(6.1,.83,'Without the terminal syndrome: 16 ambiguous first-pass flag records per node',
        ha='center',fontsize=10)
ax.text(6.1,.39,'Mathematical fault model: terminal ideal quantum syndrome projector; NOT a measured hardware certificate',
        ha='center',fontsize=8.9)
fig.tight_layout(pad=.25)
for ext in ('pdf','png'):
    fig.savefig(P/f'r17_verified_bell_factory.{ext}',dpi=170,bbox_inches='tight')
plt.close(fig)

fig,ax=plt.subplots(figsize=(7.8,4.3))
r=np.geomspace(1e-6,1e-3,151)
p2=1-(1-r)**90-90*r*(1-r)**89
for q in (1e-4,1e-3):
    miss=8*(3*q*q-2*q**3)
    ax.loglog(r,p2+miss,label=f'q = {q:g} (classical readout)')
ax.loglog(r,4005*r*r,ls=':',label='two-location union bound (measurement excluded)')
ax.set_xlabel('Independent local fault probability r')
ax.set_ylabel('Upper bound on resource infidelity')
ax.set_title('R17: 90-location single-fault correction bound')
ax.legend(loc='upper left',fontsize=9)
ax.grid(which='both',alpha=.25)
fig.tight_layout()
for ext in ('pdf','png'):
    fig.savefig(P/f'r17_error_budget.{ext}',dpi=170)
plt.close(fig)
