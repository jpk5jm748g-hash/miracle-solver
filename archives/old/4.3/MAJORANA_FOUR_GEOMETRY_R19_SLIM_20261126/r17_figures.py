#!/usr/bin/env python3
"""Reproducible A4 model blueprint and publication diagnostics."""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle,Circle,Arc,FancyArrowPatch
R=Path(__file__).resolve().parent
r=json.loads((R/'r14_r17_results.json').read_text()); s=json.loads((R/'r13_results.json').read_text())
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'font.family':'DejaVu Sans'})
fig,ax=plt.subplots(2,2,figsize=(7,5.5),layout='constrained')
b=r['r14_fixed_momentum_bands'];a=np.array([d['a_nm'] for d in b]);g=1000*np.array([d['numeric_gap_meV'] for d in b]);
ax[0,0].plot(a,g,'o-');ax[0,0].axhline(1000*r['r15_gap_certificate']['full_gap_lower_meV'],ls='--',label='Exact lower bound');ax[0,0].set(xlabel='Lattice spacing (nm)',ylabel='Gap (µeV)',title='(a) Full parent-embedded bulk');ax[0,0].legend(fontsize=7)
m=r['r14_mesh'];n=[d['n'] for d in m];ax[0,1].loglog(n,[d['poisson_error'] for d in m],'o-',label='Poisson');ax[0,1].loglog(n,[d['london_error'] for d in m],'s-',label='London');ax[0,1].set(xlabel='Cells per axis',ylabel='Amplitude error',title='(b) Periodic field convergence');ax[0,1].legend(fontsize=7)
f=r['r15_finite_wire'];xs=[2,4,8];fks=['L2000_a10','L4000_a10','L8000_a10'];ax[1,0].semilogy(xs,[f[k]['E2'] for k in fks],'s-',label='Next energy');ax[1,0].semilogy(xs[:2],[f[k]['E1'] for k in fks[:2]],'o-',label='Lowest energy');ax[1,0].scatter([8],[f[fks[2]]['residual']],marker='v',label='8 µm numerical resolution');ax[1,0].set(xlabel='Wire length (µm)',ylabel='Energy (meV)',title='(c) Open-wire spectrum');ax[1,0].legend(fontsize=7)
d=r['r16_dynamics'];ts=[x['time_ns'] for x in d];ax[1,1].plot(ts,[x['open_target_fidelity'] for x in d],'o-',label='GKSL calculation');ax[1,1].plot(ts,[x['open_fidelity_lower'] for x in d],'--',label='Analytic lower bound');ax[1,1].set(xlabel='Control duration (ns)',ylabel='Target fidelity',title='(d) Six-Majorana control');ax[1,1].legend(fontsize=7)
fig.savefig(R/'figures/r17_summary.pdf');plt.close(fig)
# A4 schematic: topological reference / measurement chain. No implied fabrication.
from matplotlib.backends.backend_pdf import PdfPages
with PdfPages(R/'device_r17_integrated.pdf') as pdf:
    fig=plt.figure(figsize=(210/25.4,297/25.4));fig.text(.075,.946,'R17 | Dimensioned reference architecture',fontsize=17,weight='bold');fig.text(.075,.914,'Gaussian – T³ – Möbius exchange – Solid Torus',fontsize=11);fig.text(.075,.886,'Schematic only · effective model, not a fabricated or wafer-ready device',fontsize=9,color='.35')
    ax=fig.add_axes([.09,.51,.82,.34]);ax.set(xlim=(0,10),ylim=(0,6));ax.axis('off')
    for i,y in enumerate([1.3,2.7,4.1]):
        ax.add_patch(Rectangle((1.2,y),6.5,.34,facecolor='#9fd0cb',edgecolor='#155e63'));ax.add_patch(Rectangle((1.2,y+.34),6.5,.20,facecolor='#ced3db',edgecolor='#576474'));ax.text(4.4,y+.15,f'Channel {i+1} · InAs + parent orbital',ha='center',va='center',fontsize=8)
        ax.add_patch(Circle((1.3,y+.17),.10,color='#d44e3b'));ax.add_patch(Circle((7.6,y+.17),.10,color='#d44e3b'))
    ax.add_patch(Rectangle((.10,1.0),.70,3.85,facecolor='#dce6f1',edgecolor='#234d70'));ax.text(.45,2.9,'L',ha='center',va='center',weight='bold');ax.add_patch(Rectangle((8.0,1.0),.7,3.85,facecolor='#dce6f1',edgecolor='#234d70'));ax.text(8.35,2.9,'R',ha='center',va='center',weight='bold')
    ax.plot([.8,1.2],[2.88,2.88],color='k');ax.plot([7.7,8],[2.88,2.88],color='k');
    ax.annotate('Z₂ exchange seam\n(two channels)',xy=(8.95,4),xytext=(9.15,5.5),ha='center',fontsize=8,arrowprops={'arrowstyle':'->','lw':.8});ax.plot([8.8,9.6,9.6,8.8],[4.25,4.25,2.85,2.85],ls='--',color='#76569d');ax.plot([8.8,9.3,9.3,8.8],[2.85,2.85,4.25,4.25],ls=':',color='#76569d');ax.text(4.4,.55,'Independent phase controls θ₁, θ₂, θ₃; reference θ₀',ha='center',fontsize=9)
    fig.text(.09,.465,'Figure A. Open-wire probes and optional exchange closure. Red markers denote\nmodel edge regions, not observed Majorana particles. Separate open and ring tests.',fontsize=9)
    fig.text(.09,.402,'REFERENCE INPUTS / MODEL VALUES',weight='bold',fontsize=10)
    rows=[('Material reference (Antipov et al., PRX 8, 031041)','m* = 0.026 mₑ; α = 0.01 eV nm; εᵣ = 15.15'),('Bare signed Zeeman factors','InAs −15, Al +2; |B| = 0.691039 T'),('Specified model, not a measured parent','Δₚ = 0.34 meV; λ = 0.25 meV; ξₚ = 0'),('Mesh and test lengths','a ≤ 10 nm; L = 2, 4, 8 µm'),('Exact full model gap floor','20.826446 µeV; lattice class-D sign −1')]
    yy=.369
    for t,v in rows:
        fig.text(.09,yy,t,fontsize=9,weight='medium');fig.text(.09,yy-.022,v,fontsize=9,color='.25');yy-=.061
    fig.text(.09,.045,'Physical calibration required: orbital field, actual parent gap, interface, charge and bath.',fontsize=8,color='.35');pdf.savefig(fig);plt.close(fig)
    fig=plt.figure(figsize=(210/25.4,297/25.4));fig.text(.075,.946,'R17 | Junction dynamics and certification',fontsize=17,weight='bold');fig.text(.075,.913,'Six Majorana control model with a spectator pair',fontsize=10)
    ax=fig.add_axes([.09,.60,.82,.25]);ax.set(xlim=(-2.5,2.5),ylim=(-1.8,2.1));ax.axis('off');pts=[(0,0),(-1.7,0),(1.7,0),(0,1.4),(1.1,-1.25),(-1.1,-1.25)]
    for j in [1,2,3]:ax.plot([0,pts[j][0]],[0,pts[j][1]],lw=5,color='#a5c9d3',solid_capstyle='round');ax.text(.52*pts[j][0]+.10,.52*pts[j][1]+.16,f'n{j}',fontsize=9)
    ax.plot([pts[4][0],pts[5][0]],[pts[4][1],pts[5][1]],ls='--',color='.5');
    for j,(x,y) in enumerate(pts):ax.add_patch(Circle((x,y),.19,fc='#155e63' if j==0 else '#f0a64a',ec='white'));ax.text(x,y,f'γ{j}',ha='center',va='center',fontsize=9,color='white' if j==0 else 'black')
    ax.text(0,-1.65,'spectator pair',ha='center',fontsize=8);fig.text(.09,.563,'Figure B. Ideal controlled couplings H = i E_c γ₀(n₁γ₁+n₂γ₂+n₃γ₃)/2.\nControl triangle e₃ → e₁ → e₂ → e₃, with a constant excitation gap E_c.',fontsize=9)
    ax=fig.add_axes([.12,.29,.76,.22]);ax.plot(ts,[x['open_target_fidelity'] for x in d],'o-',label='Numerical GKSL');ax.plot(ts,[x['open_fidelity_lower'] for x in d],'--',label='Certified bound');ax.set(xlabel='Duration (ns)',ylabel='Target fidelity',ylim=(.97,1.002));ax.legend(fontsize=8);ax.grid(alpha=.2)
    fig.text(.09,.237,'Figure C. Specified illustrative bath: Γ = 10⁻⁴ ns⁻¹, Γφ = 10⁻⁵ ns⁻¹.\nThese rates are not extracted from the static BdG calculation.',fontsize=9)
    fig.text(.09,.179,'Identification chain',fontsize=11,weight='bold');fig.text(.09,.145,'1. Independent bulk gap and class-D index.\n2. Calibrated spatial projector weights and contact responses.\n3. Parity dynamics and controlled noncommuting transformations.\n4. Explicit competing Andreev models and measurement error ledger.',fontsize=10,linespacing=1.5)
    fig.text(.09,.045,'No universal identification is inferred from a zero-bias peak or a model fidelity.',fontsize=8,color='.35');pdf.savefig(fig);plt.close(fig)
