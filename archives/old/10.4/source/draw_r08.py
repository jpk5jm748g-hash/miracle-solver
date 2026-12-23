#!/usr/bin/env python3
"""Exact device schematic and synthetic R08 optical transfer plots."""
import math, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Circle
from pathlib import Path
from scipy.special import erfcx
ROOT=Path(__file__).resolve().parents[1]
FIG=ROOT/'figures';FIG.mkdir(exist_ok=True)
r=json.loads((ROOT/'data'/'r08_resonance_results.json').read_text())
opt=r['optimum'];p=r['inputs']
plt.rcParams.update({'font.size':9,'savefig.dpi':220,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})

fig,ax=plt.subplots(figsize=(9,4.6))
k=p['kappa_total_rad_s'];i=p['internal_to_external_ratio'];eta0=opt['peak_drop_eta'];D=p['phase_diffusion_per_s']
sig=np.geomspace(.2e-9,200e-9,2000)
x=k*sig/2
B=np.sqrt(np.pi/2)*x*erfcx(x/np.sqrt(2))
ax.plot(sig*1e9,eta0*B,linewidth=2.2,label='Gaussian-averaged photon drop probability')
ax.plot(sig*1e9,eta0*B*np.exp(-D*sig),linewidth=2.2,label='Drop probability × phase visibility (synthetic merit)')
ax.axvline(opt['optimal_gaussian_sigma_s']*1e9,color='k',linewidth=.8,linestyle='--')
ax.scatter([opt['optimal_gaussian_sigma_s']*1e9],[opt['coherent_drop_merit']],zorder=3)
ax.set_xscale('log');ax.set_ylim(0,1.02)
ax.set_xlabel('Gaussian pulse envelope time σ (ns)');ax.set_ylabel('Dimensionless efficiency / coherent merit')
ax.set_title('Unique optical resonance and Gaussian-duration optimum (R08)')
ax.grid(alpha=.2);ax.legend(loc='lower right',fontsize=8)
fig.tight_layout();fig.savefig(FIG/'r08_coherent_optimum.png');fig.savefig(FIG/'r08_coherent_optimum.pdf');plt.close(fig)

fig,ax=plt.subplots(figsize=(9,4.2))
sdv=np.geomspace(1e-4,.2,250)
leak=(1-np.exp(-sdv**2))/3
base=(1-np.exp(-sdv**2))/3 + np.exp(-sdv**2)*4/9
ax.loglog(sdv,leak,linewidth=2.1,label='T³ optimum 0°,120°,240°: common-mode leakage')
ax.loglog(sdv,base,linewidth=2.1,label='T³ 0°,60°,120°: common-mode leakage')
ax.axvline(.03,color='k',linestyle='--',linewidth=.8)
ax.scatter([.03],[(1-math.exp(-.03**2))/3])
ax.set_xlabel('Independent per-controller Gaussian phase s.d. (rad)')
ax.set_ylabel('Expected common-mode leakage power fraction')
ax.set_title('Exact T³ interference rejection; not photon-loss recovery')
ax.legend(fontsize=8);ax.grid(alpha=.2,which='both')
fig.tight_layout();fig.savefig(FIG/'r08_t3_leakage.png');fig.savefig(FIG/'r08_t3_leakage.pdf');plt.close(fig)

fig,ax=plt.subplots(figsize=(12.1,5.6))
ax.set_xlim(0,12.1);ax.set_ylim(0,5.6);ax.axis('off')
def box(x,y,w,h,label,fc='#ecf2ff',ec='#243b54',fontsize=9):
 patch=FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.07,rounding_size=0.09',facecolor=fc,edgecolor=ec,linewidth=1)
 ax.add_patch(patch);ax.text(x+w/2,y+h/2,label,ha='center',va='center',fontsize=fontsize,linespacing=1.35)
def arrow(x1,y1,x2,y2,colour='#253858',dash=False):
 a=FancyArrowPatch((x1,y1),(x2,y2),arrowstyle='-|>',mutation_scale=10,lw=1.5,color=colour,linestyle='--' if dash else '-')
 ax.add_patch(a)
box(.12,2.7,1.32,1.13,'ION A\nmemory + flag QEC',fc='#f1eafa')
box(1.72,2.7,1.18,1.13,'Emission +\nQFC 1550 nm',fc='#fff3dc')
box(3.13,2.69,2.98,1.20,'G4TSM photonic integrated circuit\nGaussian pilot / T³ phase / 3 rings\nMöbius rail permutation + echo',fc='#e6f5ed',fontsize=9)
box(6.36,2.71,1.24,1.07,'FIBRE\n12.5 km',fc='#e9f2f8')
box(7.84,2.71,1.15,1.07,'CENTRAL\nBell analyzer',fc='#ffeadf')
box(9.22,2.71,1.20,1.07,'FIBRE\n12.5 km',fc='#e9f2f8')
box(10.66,2.71,1.26,1.07,'G4TSM +\nION B (mirror)',fc='#e6f5ed',fontsize=8)
for x1,x2 in [(1.44,1.72),(2.9,3.13),(6.11,6.36),(7.6,7.84),(8.99,9.22),(10.42,10.66)]:arrow(x1,3.25,x2,3.25)
box(3.3,4.40,2.63,.67,'Gaussian phase pilot and T³ controller',fc='#fff9ea',fontsize=8)
arrow(4.61,4.39,4.61,3.94,colour='#af5a00',dash=True)
box(3.35,1.17,2.58,.64,'Three balanced add-drop microrings',fc='#e6f5ed',fontsize=8)
arrow(4.62,2.67,4.62,1.87,colour='#16754a',dash=True)
box(.34,.10,11.34,.62,'Per-ring peak transmission < 1 if intrinsic loss > 0.  Resonance + phase orthogonality suppress reflection/nuisance; heralding and QEC handle loss/errors.',fc='#f6f6f6',fontsize=9)
ax.text(.25,5.32,'R08 -- PHYSICAL MODULE CONNECTION (engineering schematic, not fabricated hardware)',weight='bold',fontsize=12)
ax.text(.25,5.02,'Two photons meet at a non-superconducting central detector; repeated nodes form arbitrary finite chains.',fontsize=9)
fig.savefig(FIG/'r08_four_tool_circuit.png',bbox_inches='tight',dpi=240)
fig.savefig(FIG/'r08_four_tool_circuit.pdf',bbox_inches='tight')
plt.close(fig)
