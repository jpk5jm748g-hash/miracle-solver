#!/usr/bin/env python3
"""Reproducible vector engineering illustrations for R19; no fabricated photography."""
from pathlib import Path
import json, math
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch,FancyArrowPatch
from matplotlib.lines import Line2D
ROOT=Path(__file__).resolve().parents[1]
FIG=ROOT/'figures';DATA=ROOT/'data'
r=json.load(open(DATA/'R19_RESULTS.json'))

plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42,'axes.grid':True,'grid.alpha':.18,'savefig.facecolor':'white'})

def box(ax,x,y,w,h,txt,face='#F4F6F8',stroke='#354456',fs=10):
    patch=FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.012,rounding_size=.02',linewidth=1.15,edgecolor=stroke,facecolor=face)
    ax.add_patch(patch);ax.text(x+w/2,y+h/2,txt,ha='center',va='center',fontsize=fs,color='#243449',linespacing=1.5)

def arr(ax,start,end,color='#4c5969',lw=1.3,style='-|>',ls='solid'):
    ax.add_patch(FancyArrowPatch(start,end,arrowstyle=style,mutation_scale=13,lw=lw,color=color,linestyle=ls))

fig,ax=plt.subplots(figsize=(15,8.9));ax.axis('off');ax.set_xlim(0,1);ax.set_ylim(0,1)
ax.text(.5,.968,'R19 | Non-superconducting ion--photon quantum link: functional design',ha='center',fontsize=15,fontweight='bold',color='#17263a')
ax.text(.5,.93,'Physically meaningful ports and required measurements; not fabricated hardware, mask layout, or manufacturer schematic',ha='center',fontsize=9,color='#566170')
# Six boxes in each arm before central BSM
node_x=[.035,.18,.335,.485,.635];width=[.115,.12,.125,.115,.11];height=.105
labels=['Ca$^+$ memory register\n5 data ions + ancillas\n854 nm emission','PPLN QFC\n854 $\\to$ 1550 nm','Gaussian / $T^3$\n3 tunable SiN rings','Rail swap / echo\n2 optical rails','Fiber spool / link\nOTDR + drift']
for y,tag in [(.735,'NODE A'),(.47,'NODE B')]:
    ax.text(.045,y+.125,tag,ha='left',fontsize=11,fontweight='bold',color='#314c6b')
    for i in range(5):
        box(ax,node_x[i],y,width[i],height,labels[i],face='#EEF3F8',fs=9)
        if i<4:arr(ax,(node_x[i]+width[i],y+height/2),(node_x[i+1],y+height/2))
    ax.text(.37,y-.044,'CD bypass: active $H_{AC}(t)$ with calibrated quadrature; not supplied by a passive ring',ha='center',fontsize=8.2,color='#7d4c31')
# BSM and detectors
box(ax,.79,.57,.17,.155,'50:50 optical BSM\nmode overlap + timing\nInGaAs SPAD D1/D2',face='#F3F2ED',fs=9.5)
arr(ax,(.745,.785),(.79,.69));arr(ax,(.745,.52),(.79,.62))
box(ax,.76,.28,.20,.13,'FPGA + time tag\nherald / Pauli frame\nfeed-forward latency',face='#EDF3F0',fs=9.5)
arr(ax,(.875,.57),(.875,.41),color='#42765b')
box(ax,.25,.27,.39,.12,'Flagged syndrome verifier (R18)\n270-location model | encoded Bell readout\nR19: 20 analyzer sites, exact 2-site census',face='#F6F1E9',fs=9.5)
arr(ax,(.76,.34),(.64,.34),color='#42765b')
# FPGA classical branch is routed outside the optical signal boxes to both ion controllers.
ax.plot([.77,.735,.735,.018,.018],[.30,.30,.12,.12,.802],ls='--',lw=1.25,color='#42765b')
arr(ax,(.018,.788),(.035,.788),color='#42765b',ls='dashed')
arr(ax,(.018,.522),(.035,.522),color='#42765b',ls='dashed')
ax.text(.035,.175,'Optical quantum path',color='#4c5969',fontsize=9.5);arr(ax,(.035,.149),(.16,.149))
ax.text(.30,.175,'Classical herald / controls',color='#42765b',fontsize=9.5);arr(ax,(.30,.149),(.45,.149),color='#42765b',ls='dashed')
ax.text(.6,.175,'Detector efficiency, dark counts, afterpulsing, memory and leakage must be measured',fontsize=8.7,color='#3a4250')
ax.text(.03,.045,'Gaussian = pulse and phase inference; $T^3$ = 3 independently controlled phases; solid torus = ring geometry; Moebius = physical rail permutation.',fontsize=8.9,color='#354456')
fig.tight_layout(pad=1.2);fig.savefig(FIG/'r19_verified_hardware_architecture.pdf');fig.savefig(FIG/'r19_verified_hardware_architecture.png',dpi=170);plt.close(fig)

r0=r['exact_analyzer']
co=[float(__import__('fractions').Fraction(c)) for c in r0['polynomial_coefficients']]
xx=[10**(-6+4*i/320) for i in range(321)]
def ev(x):return max(1e-30,math.fsum(c*x**k for k,c in enumerate(co)))
y_exact=[ev(x) for x in xx]
y_upper=[min(1.,36315*x*x) for x in xx]
y_lower=[40*x*x*((1-x)**268) for x in xx]
fig,ax=plt.subplots(figsize=(8.8,5.4))
ax.loglog(xx,y_exact,label='20-site Bell analyzer: exact independent Pauli model',lw=2)
ax.loglog(xx,y_upper,'--',label='270-site: all-pair union upper bound',lw=1.6)
ax.loglog(xx,y_lower,':',label='270-site: two-detector accepted-error lower bound',lw=1.8)
ax.axvline(1e-4,color='gray',ls=':',alpha=.7)
ax.set(xlabel='Fault probability per physical site r (synthetic model)',ylabel='Logical incorrect-result probability or bound',title='Exact two-site failures vs full-circuit conservative certificate')
ax.set_ylim(1e-14,2);ax.legend(loc='lower right',fontsize=8)
ax.text(1.4e-6,2e-2,'Comparison only; 270-site 2-fault quantum propagation not exhaustive',fontsize=8,alpha=.8)
fig.tight_layout();fig.savefig(FIG/'r19_exact_two_fault_bound.pdf');fig.savefig(FIG/'r19_exact_two_fault_bound.png',dpi=185);plt.close(fig)

met=r['metrology']['urban_fiber_2024']
fig,ax=plt.subplots(figsize=(8.3,4.7))
labels=['0.2 dB/km bare-fiber model','14.35 km deployed measured link']
vals=[met['idealized_transmissivity']*100,met['measured_transmissivity']*100]
rect=ax.bar(labels,vals,width=.55,edgecolor='black',linewidth=.65)
for b,v in zip(rect,vals):ax.text(b.get_x()+b.get_width()/2,v+1.8,f'{v:.2f}%',ha='center',fontweight='bold')
ax.set_ylabel('One-way photon power transmissivity (%)')
ax.set_ylim(0,66);ax.set_title('Fiber attenuation alone understates deployment insertion loss')
ax.text(.5,.84,'Published deployed-link total 10.4 dB vs idealized 2.87 dB',transform=ax.transAxes,ha='center',fontsize=10)
ax.text(.5,.76,'Measured: Kucera et al., npj Quantum Information 10, 88 (2024)\nNot a measurement on this proposed 4-Tool apparatus',transform=ax.transAxes,ha='center',fontsize=8.2)
fig.tight_layout();fig.savefig(FIG/'r19_published_loss_comparison.pdf');fig.savefig(FIG/'r19_published_loss_comparison.png',dpi=185);plt.close(fig)
print('Saved R19 3 vector PDF + 3 preview PNG figures')
