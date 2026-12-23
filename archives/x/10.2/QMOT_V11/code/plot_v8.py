import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
r=Path(__file__).resolve().parents[1]; d=json.loads((r/'data/results_v8.json').read_text())
fig,ax=plt.subplots(figsize=(7.1,3.8)); w=np.linspace(-5,5,2001)
for row in d['band'][:3]:
 a,b=row['a'],row['b']; ls=row['links']; n=len(ls)+1
 diag=np.array([a]+[.1]*(n-2)+[b]);H=np.diag(ls,1)+np.diag(ls,-1)
 M=diag[None,:,None]*np.eye(n)[None,:,:]+1j*(H[None,:,:]-w[:,None,None]*np.eye(n)[None,:,:]);S=np.linalg.inv(M);eta=4*(a-.1)*(b-.1)*abs(S[:,-1,0])**2
 ax.plot(w,eta,label=f"{n} modes; noise cap {row['noise_budget']:.0e}")
 ax.axhline(row['eta_lower'],ls=':',color=ax.lines[-1].get_color(),lw=.8)
ax.set(xlabel='Detuning (MHz)',ylabel='External photon transfer',ylim=(.74,1.01));ax.grid(alpha=.25);ax.legend(loc='lower center',fontsize=9);fig.tight_layout();fig.savefig(r/'figures/v8_band.pdf');plt.close(fig)
# Topology schematic; not a physical mask.
fig,ax=plt.subplots(figsize=(7.1,2.5));ax.set_xlim(0,10);ax.set_ylim(0,4);ax.axis('off')
from matplotlib.patches import FancyBboxPatch
for x,label in [(1.6,'Microwave\nrail 0'),(4.2,'Optical\nrail 0'),(1.6,'Microwave\nrail 1'),(4.2,'Optical\nrail 1')]:pass
for y,l in [(2.8,0),(1.2,1)]:
 for x,t in [(1.5,f'MW rail {l}'),(5.0,f'Optical rail {l}')]:
  ax.add_patch(FancyBboxPatch((x-.9,y-.34),1.8,.68,boxstyle='round,pad=.05',fc='#eef3f6',ec='#2f536a'));ax.text(x,y,t,ha='center',va='center',fontsize=10)
 ax.annotate('',xy=(4.05,y),xytext=(2.45,y),arrowprops=dict(arrowstyle='->',lw=1.7,color='#2f536a'));ax.text(3.25,y+.18,'g(t)',ha='center',fontsize=9)
ax.add_patch(FancyBboxPatch((2.48,1.75),1.55,.50,boxstyle='round,pad=.08',fc='#f6f0e3',ec='#997b31'));ax.text(3.25,2,'Shared pump',ha='center',va='center',fontsize=10)
for y in [1.45,2.55]:ax.annotate('',xy=(3.25,y),xytext=(3.25,2.0+(.32 if y>2 else -.32)),arrowprops=dict(arrowstyle='->',color='#997b31'))
ax.text(8,2,'One excitation:\n|0⟩ = rail 0\n|1⟩ = rail 1\nVacuum = erasure',ha='center',va='center',fontsize=11);ax.annotate('',xy=(6.65,2),xytext=(5.95,2),arrowprops=dict(arrowstyle='->',color='#2f536a'))
fig.tight_layout();fig.savefig(r/'figures/shared_pump_v8.pdf');fig.savefig(r/'figures/shared_pump_v8.svg');plt.close(fig)
