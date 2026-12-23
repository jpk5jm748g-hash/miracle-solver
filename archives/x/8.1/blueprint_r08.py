"""R08 blueprint (logical connectivity and control planes, no foundry geometry)."""
from pathlib import Path
import json, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle
P=Path(__file__).resolve().parent
r=json.loads((P/'r08_local_checks.json').read_text()); d=np.genfromtxt(P/'common_release_r08.csv',delimiter=',',names=True)
plt.rcParams.update({'font.size':9,'font.family':'DejaVu Sans'})
fig=plt.figure(figsize=(11.7,8.3),facecolor='white');fig.text(.055,.95,'R08  |  Common-mode release and herald-before-route QPIC',fontsize=17,fontweight='bold');fig.text(.055,.918,'Logical engineering blueprint — illustrative rates; no validated mask, PDK or physical dimensions',color='#4c6171',fontsize=10)
ax=fig.add_axes([.055,.57,.89,.30]);ax.set_xlim(0,15);ax.set_ylim(0,4);ax.axis('off');ax.set_title('A   100-tile wafer control and optical data planes',loc='left',fontweight='bold')
def box(ax,x,y,w,h,s,fc='#e6eff4',ec='#325b72'):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.025',facecolor=fc,edgecolor=ec,linewidth=1.1));ax.text(x+w/2,y+h/2,s,ha='center',va='center',fontsize=9)
def arrow(ax,x,y,x2,y2,style='-',color='#325b72'):
    ax.add_patch(FancyArrowPatch((x,y),(x2,y2),arrowstyle='-|>',mutation_scale=11,color=color,lw=1.2,linestyle=style))
for x,w,s in [(.1,2.45,'108 candidate\nsource + storage cells'),(3.1,2.35,'Individually\ncontrolled release'),(6.0,2.55,'128-port Beneš\n13 switching stages'),(9.15,2.4,'100 selected\noptical outputs'),(12.15,2.6,'Application / detector\n(not a herald)')]:box(ax,x,1.45,w,1.15,s)
for x1,x2 in [(2.55,3.1),(5.45,6.0),(8.55,9.15),(11.55,12.15)]:arrow(ax,x1,2.025,x2,2.025)
box(ax,.55,3.0,3.2,.65,'Readiness flags (nondestructive)','#f7ecd6','#a77b33');box(ax,4.5,3.0,3.6,.65,'Controller: select + route + phase','#f7ecd6','#a77b33');arrow(ax,1.3,2.6,1.3,3.0,'--','#a77b33');arrow(ax,3.75,3.33,4.5,3.33,'--','#a77b33');arrow(ax,5.6,3.0,4.4,2.6,'--','#a77b33');arrow(ax,7.3,3.0,7.3,2.6,'--','#a77b33')
ax.text(.12,.75,'Per tile: 108 candidate cells, 20 unused inputs, 28 unused outputs; 832 ideal 2×2 switches.',fontsize=9);ax.text(.12,.35,'Total: 10,800 candidates, 10,000 outputs, 83,200 ideal 2×2 switches.  Final loss is not recovered by readiness flags.',fontsize=9,color='#4c6171')
ax1=fig.add_axes([.08,.13,.40,.34]);ax1.set_title('B   Three-source common release',loc='left',fontweight='bold');ax1.plot(d['t'],d['f'],color='#b85632',label='Common intensity f(t)',lw=2);ax1.plot(d['t'],d['F'],color='#305e77',label='Cumulative probability F(t)',lw=2);ax1.axvline(r['common']['bottleneck_change_times'][0],color='#909090',ls='--',lw=1);ax1.set_xlabel('Normalized release time');ax1.set_ylabel('Intensity / probability');ax1.grid(alpha=.18);ax1.legend(loc='best',fontsize=8)
ax2=fig.add_axes([.57,.13,.36,.34]);ax2.set_title('C   Finite per-bin phase control',loc='left',fontweight='bold');ph=r['finite_phase'];n=len(ph['weights'])
for i,p in enumerate(ph['phase_settings']):ax2.plot(np.arange(n+2),[0]+p+[0],marker='.',lw=1.4,label=f'Cell {i+1}')
ax2.set_ylabel('Ideal MZI phase (rad)');ax2.set_xlabel('Round-trip bin (0 and 17: closed)');ax2.grid(alpha=.18);ax2.legend(loc='lower center',fontsize=8,ncol=3);fig.text(.055,.05,'All optical carriers and time bins must be matched. Actuator voltage, delay, thermal load and nondestructive flag implementation are not yet certified.',fontsize=9,color='#4c6171')
fig.savefig(P/'blueprint_r08.pdf');fig.savefig(P/'blueprint_r08.png',dpi=140)
