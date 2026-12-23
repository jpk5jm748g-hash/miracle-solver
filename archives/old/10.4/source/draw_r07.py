#!/usr/bin/env python3
import json,math,pathlib
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch,FancyArrowPatch
P=pathlib.Path(__file__).resolve().parent.parent
D=json.loads((P/'data/results_r07.json').read_text())
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42,'savefig.dpi':200})

fig,ax=plt.subplots(figsize=(14.0,8.4))
ax.set_xlim(0,14);ax.set_ylim(0,8.5);ax.axis('off')

def block(x,y,w,h,title,detail='',fc='#eef2f7',fs=10):
 r=FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.08', linewidth=1.10, edgecolor='#263749', facecolor=fc)
 ax.add_patch(r)
 ax.text(x+w/2,y+h*.69,title,ha='center',va='center',fontsize=fs,fontweight='semibold',color='#142536')
 if detail: ax.text(x+w/2,y+h*.28,detail,ha='center',va='center',fontsize=8.1,color='#394b60')

def arr(x1,y1,x2,y2,label=None):
 ax.add_patch(FancyArrowPatch((x1,y1),(x2,y2),arrowstyle='-|>',mutation_scale=11,lw=1.15,color='#445569'))
 if label:ax.text((x1+x2)/2,(y1+y2)/2+.13,label,ha='center',fontsize=8,color='#263749')
ax.text(.25,8.08,'R07 | Symmetric two-link trapped-ion quantum repeater',fontsize=17,fontweight='bold',color='#0e253d')
ax.text(.25,7.64,'Gaussian / T³ / solid-torus rings / Möbius-type dual-rail exchange integrated at both optical ports',fontsize=9,color='#58697b')
# top bar = two local independent calibrated controllers, not quantum data line
block(.5,6.43,6.0,.88,'Gaussian posterior & T³ control  A','Three independent phase controls / covariance eigenvalue',fc='#e2f0fb')
block(7.5,6.43,6.0,.88,'Gaussian posterior & T³ control  B','Three independent phase controls / covariance eigenvalue',fc='#e2f0fb')
# main symmetric photon lines
block(.25,4.18,2.15,1.19,'ION SOURCE A','memory ion + QFC 1550',fc='#ecf1f6')
block(2.72,4.18,2.26,1.19,'FOUR-TOOL OPTICS A','3 SiN rings; D-S-D echo',fc='#e6f4eb')
block(5.24,4.18,.75,1.19,'FIBER','ℓ/2',fc='#f4ede1',fs=8.8)
block(6.22,4.18,1.56,1.19,'2-CLICK BSM','Central herald',fc='#ffeeda',fs=9.2)
block(8.02,4.18,.75,1.19,'FIBER','ℓ/2',fc='#f4ede1',fs=8.8)
block(9.03,4.18,2.26,1.19,'FOUR-TOOL OPTICS B','3 SiN rings; D-S-D echo',fc='#e6f4eb')
block(11.6,4.18,2.15,1.19,'ION SOURCE B','memory ion + QFC 1550',fc='#ecf1f6')
for x1,x2 in [(2.4,2.72),(4.98,5.24),(5.99,6.22)]:arr(x1,4.77,x2,4.77)
for x1,x2 in [(11.6,11.29),(9.03,8.77),(8.02,7.78)]:arr(x1,4.77,x2,4.77)
arr(3.8,6.43,3.8,5.37)
arr(10.2,6.43,10.2,5.37)
block(.6,1.97,4.5,1.00,'ION MEMORY A + FAULT VERIFICATION','[[5,1,3]] + 2 flags + repeated syndrome',fc='#ebf2ff')
block(8.9,1.97,4.5,1.00,'ION MEMORY B + FAULT VERIFICATION','[[5,1,3]] + 2 flags + repeated syndrome',fc='#ebf2ff')
block(5.65,1.76,2.7,1.17,'CLASSICAL HERALD','Pauli frame + Bell swap',fc='#f4f2ff')
arr(1.35,4.18,1.35,2.97)
arr(12.65,4.18,12.65,2.97)
arr(7.0,4.18,7.0,2.93,'herald')
arr(5.1,2.45,5.65,2.45)
arr(8.9,2.45,8.35,2.45)
block(2.55,.31,8.9,.95,'ANALYTICAL STATUS','Exact 2-link wait law / noisy readout bound / false-herald floor / conditional fidelity',fc='#f0f2f5')
ax.text(7.0,.08,'Concept-level electronics and optical routing only; no fabricated chip, hidden converter, or measured performance.',ha='center',fontsize=8.6,color='#5a6774')
fig.tight_layout();fig.savefig(P/'figures/r07_integrated_wiring.png',bbox_inches='tight',dpi=180)
fig.savefig(P/'figures/r07_integrated_wiring.pdf',bbox_inches='tight');plt.close(fig)
# error tradeoffs
fig,ax=plt.subplots(figsize=(9.5,5.0))
rs=[int(k) for k in D['verification_round_bounds']]
d=[D['verification_round_bounds'][str(k)]['total_decoding_error_bound'] for k in rs]
ax.plot(rs,d,'o-',label='Total upper bound (incl. verification gate faults)')
ax.plot(rs,[D['verification_round_bounds'][str(k)]['syndrome_majority_error_upper'] for k in rs],'^--',label='Four-bit majority misread bound')
ax.plot(rs,[D['verification_round_bounds'][str(k)]['syndrome_data_fault_upper'] for k in rs],'s--',label='Verifier quantum-fault bound')
ax.set_xlabel('Odd number R of redundant stabilizer readout rounds')
ax.set_ylabel('Probability upper bound')
ax.set_title('Syndrome redundancy is not free: synthetic R07 gate-noise tradeoff')
ax.set_yscale('log');ax.grid(alpha=.25);ax.legend(fontsize=8)
fig.tight_layout();fig.savefig(P/'figures/r07_verification_tradeoff.png',dpi=180)
fig.savefig(P/'figures/r07_verification_tradeoff.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(9.5,5.2))
labels=['Reference-like\nsynthetic','High-efficiency\ntarget','Stretch\ntarget']
values=[c['V_mem_exact'] for c in D['cases']]
ax.bar(labels,values,width=.52)
ax.set_ylim(0,1.05);ax.set_ylabel('Exact mean memory coherence factor')
ax.set_title('Two-link geometric herald delay and finite $T_2$')
for i,c in enumerate(D['cases']):
 ax.text(i,values[i]+.019,f"{values[i]:.4f}",ha='center',fontsize=9)
ax.grid(axis='y',alpha=.2)
fig.tight_layout();fig.savefig(P/'figures/r07_memory_visibility.png',dpi=180)
fig.savefig(P/'figures/r07_memory_visibility.pdf');plt.close(fig)
print('R07 figures written')
