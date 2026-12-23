"""Draw a dimensioned system-level blueprint, not a fabricated collector."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle, FancyBboxPatch, FancyArrowPatch, Arc
import json
D=Path(__file__).resolve().parent
plt.rcParams.update({'font.size':9,'font.family':'DejaVu Sans','pdf.fonttype':42})
fig=plt.figure(figsize=(9,6.4),facecolor='white'); ax=fig.add_axes([.055,.51,.42,.39]); ax.set_aspect('equal');ax.axis('off');ax.set_xlim(-1.55,1.55);ax.set_ylim(-1.48,1.48)
ax.add_patch(Circle((0,0),.3,fc='#c69a35',ec='#755717'));ax.add_patch(Circle((0,0),.2,fc='white',ec='#755717'))
for j in range(32):
    th=2*np.pi*j/32; ax.add_patch(Circle((1.25*np.cos(th),1.25*np.sin(th)),.044,fc=['#1d5b89','#b14445'][j%2],ec='none'))
ax.add_patch(Circle((0,0),1.25,fill=False,ls=':',lw=.7,color='.5'));ax.annotate('',xy=(1.25,0),xytext=(0,0),arrowprops=dict(arrowstyle='<->',color='.3',lw=.9));ax.text(.66,.1,'308.3 nm',ha='center',fontsize=8)
ax.annotate('Au torus\n61.7 / 12.3 nm',xy=(.17,.22),xytext=(-1.1,.67),fontsize=8,arrowprops=dict(arrowstyle='-',lw=.8));ax.text(0,-1.44,'32 axial transition sites • alternating phase ±',ha='center',fontsize=8)
ax2=fig.add_axes([.52,.51,.43,.39]);ax2.set_xlim(0,1);ax2.set_ylim(0,1);ax2.axis('off'); ax2.set_aspect('equal')
ax2.add_patch(Circle((.5,.52),.34,fill=False,ec='#1d5b89',lw=1.5));ax2.plot([.45,.55],[.856,.856],color='white',lw=5);ax2.plot([.45,.55],[.184,.184],color='white',lw=5);ax2.add_patch(Rectangle((.37,.5),.26,.04,fc='#c69a35',ec='none'));ax2.annotate('polar half-angle 8.11°',xy=(.54,.855),xytext=(.55,.96),fontsize=8,ha='center',arrowprops=dict(arrowstyle='-',lw=.8));ax2.text(.5,.045,'99% ideal angular acceptance\nactual optical assembly unverified',ha='center',fontsize=8)
fig.text(.055,.95,'R08  |  COLLECTIVE EMISSION INTERFACE',fontsize=15,fontweight='bold',color='#182a3d');fig.text(.055,.916,'1.550 µm nominal carrier  •  local Drude vacuum geometry  •  system-level requirements',fontsize=9,color='.3')
a=fig.add_axes([.055,.245,.89,.24]);a.set_xlim(0,1);a.set_ylim(0,1);a.axis('off')
def box(x,y,w,h,txt,fc='#eaf1f5'):
    a.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.009',fc=fc,ec='#54728b',lw=1));a.text(x+w/2,y+h/2,txt,ha='center',va='center',fontsize=8)
def arrow(x,y,u,v):a.add_patch(FancyArrowPatch((x,y),(u,v),arrowstyle='<->',mutation_scale=11,color='#475569',lw=1))
box(.015,.45,.19,.28,'Matched input/output\ntemporal mode');box(.255,.45,.19,.28,'External attenuator\nT ≥ 0.9999');box(.495,.45,.19,.28,'Scalar reciprocal\nfeedback |r| ≤ 0.005');box(.735,.45,.245,.28,'Belt-matched bright port\nAu torus + emitter array');
for x,u in [(.205,.255),(.445,.495),(.685,.735)]:arrow(x,.59,u,.59)
box(.735,.025,.245,.24,'Alternating Stark control\ng = 10⁴ Γ₀; ± sites',fc='#f4e9d7');arrow(.858,.265,.858,.45)
a.text(.015,.22,'Uniform population loss & site dephasing: each ≤ 2.5 × 10⁻⁷ Γ₀',fontsize=8);a.text(.015,.08,'Residual coherent error ≤ 10⁻⁷ Γ₀; zero-delay / rank-one assumption',fontsize=8)
fig.text(.055,.188,'Four-geometry roles',fontsize=10,fontweight='bold',color='#182a3d');fig.text(.055,.149,'Gaussian: compact transition profile / spectral tails     •     T³: computational Fourier kernel',fontsize=8.7);fig.text(.055,.119,'Möbius: involution / alternating phase     •     Solid torus: actual conducting volume',fontsize=8.7)
fig.text(.055,.06,'NOT fabrication-ready: host, collector scattering/delay, local addressing and microscopic noise remain unverified.',fontsize=8,color='#8a3232')
fig.savefig(D/'r08_blueprint.pdf',bbox_inches=None);plt.close(fig)
# Frequency sweep diagnostics with same mesh method, not interval enclosures.
rs=json.loads((D/'r08_spectrum.json').read_text())['rows'];fig,ax=plt.subplots(figsize=(7.5,3.7));
for n in (4,6):
    for mode,lab in [(0,'bright'),(16,'dark')]:
        r=[z for z in rs if z['n']==n and z['mode']==mode];ax.loglog([z['q'] for z in r],[z['total'] for z in r],marker='o',ms=3,ls='-' if n==6 else '--',label=f'{lab}, n={n}')
ax.set(xlabel=r'Normalized frequency $q=\omega/\omega_0$',ylabel=r'Discrete total rate / $\Gamma_0$');ax.grid(alpha=.2,which='both');ax.legend(ncol=2,fontsize=8);fig.tight_layout();fig.savefig(D/'r08_spectrum_plot.pdf');plt.close(fig)
