#!/usr/bin/env python3
"""Vector plots for the R18 fault-tolerant verification certificate."""
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import numpy as np
ROOT=Path(__file__).resolve().parents[1]; FIG=ROOT/'figures'; FIG.mkdir(exist_ok=True)
D=json.loads((ROOT/'data'/'R18_RESULTS.json').read_text())

# Full optical-to-Bell information flow. Architectural labels deliberately
# distinguish unverified physical source and the mathematically audited part.
fig,ax=plt.subplots(figsize=(13.5,5.1));ax.set_xlim(0,14.1);ax.set_ylim(0,5.2);ax.axis('off')
boxes=[
 (0.2,2.05,2.6,1.15,'Four-tool photonic input\n5 physical Bell pairs','Not certified: source/\nfiber & conversion'),
 (3.2,2.05,2.15,1.15,'FLAGGED PREP\n8 checks / 90 sites','846 Pauli labels'),
 (5.75,2.05,2.15,1.15,'VERIFY V1\n8 checks / 80 sites','816 Pauli labels'),
 (8.30,2.05,2.15,1.15,'VERIFY V2\n8 checks / 80 sites','816 Pauli labels'),
 (10.85,2.05,2.8,1.15,'R15 LOGICAL BELL\n5 CNOT + 5 H + 10 readouts','20 sites / 100 labels'),
]
colors=['#F4F0E9','#DCE9F7','#E5F1E7','#E5F1E7','#DCE9F7']
for (x,y,w,h,label,sub),fc in zip(boxes,colors):
 ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.11,rounding_size=0.12',facecolor=fc,edgecolor='#263447',lw=1.2))
 ax.text(x+w/2,y+0.72,label,ha='center',va='center',fontsize=10,weight='bold',color='#17263B')
 ax.text(x+w/2,y+0.24,sub,ha='center',va='center',fontsize=8,color='#38475C')
for x0,x1 in [(2.85,3.15),(5.4,5.69),(7.96,8.24),(10.5,10.79)]:
 ax.add_patch(FancyArrowPatch((x0,2.62),(x1,2.62),arrowstyle='-|>',mutation_scale=15,lw=1.8,color='#334D69'))
ax.text(7.95,4.65,'R18: NO-ORACLE FINITE-CIRCUIT VALIDATION',ha='center',fontsize=14,weight='bold',color='#17263B')
ax.text(8.1,3.7,'V1 syndrome = V2 syndrome   AND   no verifier flag',ha='center',fontsize=10,color='#20334C')
ax.plot([6.65,9.2],[1.95,1.25],color='#B43A31',lw=1.6)
ax.text(6.5,0.97,'Reject / discard on disagreement or verifier flag',fontsize=10,weight='bold',color='#B43A31')
ax.text(6.15,0.36,'Accepted with <= 1 listed fault: exact logical Bell outcome (not necessarily an exact raw Bell state)',fontsize=10,color='#103C2A')
fig.tight_layout(pad=0.3)
fig.savefig(FIG/'r18_noisy_verifier_circuit.pdf',bbox_inches='tight')
fig.savefig(FIG/'r18_noisy_verifier_circuit.png',dpi=200,bbox_inches='tight')
plt.close(fig)

rates=np.geomspace(1e-7,1e-3,230)
L=270; A=440/3
# Stable binomial p>=2 via sum terms, double precision adequate on domain.
from math import lgamma,log,exp
p2=[];correct=[];acc=[]
for r in rates:
 v=sum(exp(lgamma(L+1)-lgamma(k+1)-lgamma(L-k+1)+k*log(r)+(L-k)*log1p(-r)) for k in range(2,L+1)) if False else None
 p0=(1-r)**L
 p1=L*r*(1-r)**(L-1)
 # exact stable at small r using scipy binom.sf, reliable
 from scipy.stats import binom
 v=float(binom.sf(1,L,r))
 a=p0+A*r*(1-r)**(L-1)
 p2.append(v);correct.append(max(0,1-v/a));acc.append(a)
fig,ax=plt.subplots(figsize=(8.7,4.7))
ax.plot(rates,np.array(p2),label='Unconditional upper bound on accepted wrong outcomes',lw=2)
ax.plot(rates,1-np.array(correct),label='Conditional logical error upper bound',lw=2,ls='--')
ax.set_xscale('log');ax.set_yscale('log');ax.set_xlabel('Local Pauli-location fault probability r')
ax.set_ylabel('Probability bound');ax.grid(True,alpha=.25)
ax.legend(fontsize=9,loc='upper left');ax.set_title('R18 logical Bell readout: all 270 declared locations')
fig.tight_layout();fig.savefig(FIG/'r18_noise_certificate.pdf');fig.savefig(FIG/'r18_noise_certificate.png',dpi=190);plt.close(fig)
print('R18 FIG PASS')
