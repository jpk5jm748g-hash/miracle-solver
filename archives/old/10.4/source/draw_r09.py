#!/usr/bin/env python3
"""Produce factual schematic and computed trajectory/sensitivity charts. No photos here."""
from pathlib import Path
import numpy as np, json, sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Circle, Arc
sys.path.insert(0,str(Path(__file__).resolve().parent))
from r09_darkstate import compute,T
root=Path(__file__).resolve().parents[1]
figdir=root/'figures';figdir.mkdir(exist_ok=True)
results,sim=compute(write=False)

# Schematic
fig,ax=plt.subplots(figsize=(14.2,7.5))
ax.set(xlim=(0,14),ylim=(0,8));ax.axis('off')

def block(x,y,w,h,title,detail='',face='#ecf3ff'):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.10,rounding_size=.18',linewidth=1.7,edgecolor='#1d477d',facecolor=face))
    ax.text(x+w/2,y+h*.66,title,ha='center',va='center',fontsize=12.5,fontweight='bold',color='#17365c')
    if detail:ax.text(x+w/2,y+h*.30,detail,ha='center',va='center',fontsize=10.1,color='#26374b')

def arrow(x0,y0,x1,y1,lab=None):
    ax.add_patch(FancyArrowPatch((x0,y0),(x1,y1),arrowstyle='-|>',mutation_scale=16,lw=1.8,color='#395d8c'))
    if lab: ax.text((x0+x1)/2,(y0+y1)/2+.16,lab,ha='center',fontsize=10)

ax.text(7,7.67,'Loss-avoiding, actively controlled three-mode quantum transfer',ha='center',va='center',fontsize=18,fontweight='bold')
block(.35,5.3,2.55,1.2,'Gaussian controller','g(t), theta(t), theta-dot',face='#dff5ea')
block(3.35,5.3,2.35,1.2,'T^3 phase control','AB=0, BC=0, AC=90 deg',face='#edf0ff')
block(6.15,5.3,2.5,1.2,'Midpoint rail swap','S(A)=C; S(C)=A',face='#fcf2de')
block(9.10,5.3,4.15,1.2,'Photonic qubit / final readout','|A>  --->  |C> in 40 ns',face='#dff5ea')
for (xa,xb) in [(2.90,3.35),(5.70,6.15),(8.65,9.10)]:arrow(xa,5.9,xb,5.9)

# modes on waveguide
for x,label,desc,color in [(2.3,'A','input rail; gamma_A=0','#d8f5de'),(7.0,'B','lossy solid-torus ring; kappa_B>0','#fbe2e0'),(11.6,'C','output rail; gamma_C=0','#d8f5de')]:
    ax.add_patch(Circle((x,2.6),.72,edgecolor='#24558b',linewidth=2.5,facecolor=color))
    ax.text(x,2.71,label,fontsize=24,fontweight='bold',ha='center')
    ax.text(x,1.72,desc,fontsize=10,ha='center')
arrow(3.05,2.8,6.2,2.8,'g(t) sin(theta)')
arrow(7.77,2.8,10.88,2.8,'g(t) cos(theta)')
# CD bypass
ax.plot([2.5,2.5,11.3,11.3],[3.35,4.35,4.35,3.35],color='#a45a1b',linewidth=3)
ax.text(6.85,4.54,'Counterdiabatic bypass:  i theta-dot(t)  (quadrature drive)',fontsize=12,ha='center',fontweight='bold',color='#995317')
ax.text(7,0.70,'Exact dark trajectory: |D(t)> = cos(theta)|A> - sin(theta)|C>,   P_B(t) = 0,   P_C(T) = 1',ha='center',fontsize=13,weight='bold')
ax.text(7,.26,'Conceptual circuit -- not a fabricated chip, measured efficiency, or full Maxwell solution',ha='center',fontsize=9.5,color='gray')
fig.tight_layout()
for ext in ['png','pdf']:fig.savefig(figdir/('r09_darkstate_circuit.'+ext),dpi=185,bbox_inches='tight')
plt.close(fig)

# trajectory
fig,ax=plt.subplots(figsize=(10.5,5.4))
r=sim['ideal_mobius_cd'];nc=sim['no_counterdiabatic']
t=np.array(r['t_ns'])
ax.plot(t,r['p_A_t'],label='Ideal CD |A|²')
ax.plot(t,r['p_C_t'],label='Ideal CD |C|²',linewidth=2.2)
ax.plot(t,r['p_B_t'],label='Ideal CD |B|² (below numerical resolution)',ls=':')
ax.plot(t,nc['p_C_t'],label='No CD |C|²',ls='--')
ax.plot(t,nc['p_lost_t'],label='No CD photon loss',ls='-.')
ax.axvline(20,ls=':',lw=1)
ax.set(xlabel='Control time (ns)',ylabel='Unconditional population',title='Open-system model: exact middle-resonator avoidance',ylim=(-.025,1.035),xlim=(0,40));ax.grid(alpha=.22);ax.legend(fontsize=9,loc='center right')
fig.tight_layout()
for ext in ['png','pdf']:fig.savefig(figdir/('r09_trajectories.'+ext),dpi=185,bbox_inches='tight')
plt.close(fig)

# target sensitivity
cats=['Exact CD','Middle detuned\n1 GHz','CD phase error\n0.001 rad','CD gain error\n0.1%','Endpoint loss\n1e4/s','No CD']
ks=['ideal_mobius_cd','intermediate_1GHz_detuning','cd_phase_error_1mrad','cd_amplitude_error_0p1pct','equal_rail_loss_1e4_s','no_counterdiabatic']
loss=np.array([max(0,1-sim[k]['p_C']) for k in ks])
fig,ax=plt.subplots(figsize=(10.8,5))
ax.bar(np.arange(len(cats)),np.maximum(loss,1e-16))
ax.set_xticks(np.arange(len(cats)),cats,fontsize=9)
ax.set_yscale('log')
ax.set_ylim(1e-16,1)
ax.set_ylabel('1 - P(output photon) (logarithmic)')
ax.set_title('Exact model versus perturbations: 100% is a protected-subspace property')
ax.grid(axis='y',which='both',alpha=.3)
ax.text(.02,.06,'Values at numerical precision are plotted at 1e-16 for display.',transform=ax.transAxes,fontsize=8,color='gray')
fig.tight_layout()
for ext in ['png','pdf']:fig.savefig(figdir/('r09_sensitivity.'+ext),dpi=185,bbox_inches='tight')
plt.close(fig)
print('R09 figures written',[(p.name,p.stat().st_size) for p in sorted(figdir.glob('r09*'))])
