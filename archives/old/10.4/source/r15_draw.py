#!/usr/bin/env python3
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle, FancyBboxPatch, Rectangle, FancyArrowPatch
from pathlib import Path
P=Path(__file__).resolve().parents[1]/'figures'
P.mkdir(exist_ok=True)

fig=plt.figure(figsize=(11.6,6.7),facecolor='white')
ax=fig.add_axes([0.035,.10,.93,.85]);ax.set_xlim(0,11.6);ax.set_ylim(0,7.8);ax.axis('off')
ax.text(.05,7.47,'Encoded Bell analyzer: non-superconducting five-qubit circuit',fontsize=15,weight='bold')
# Front-end boxes represent mathematically distinct stages
stages=[('Gaussian','temporal pulse'),('T^3 phase','3 ring controls'),('Solid-torus','ring resonators'),('Mobius','dual-rail swap'),('Ion memories','blocks A and B')]
xpos=[.1,2.35,4.60,6.85,9.1]
for j,((title,detail),x) in enumerate(zip(stages,xpos)):
    box=FancyBboxPatch((x,6.16),2.05,.78,boxstyle='round,pad=0.07',linewidth=1.2,edgecolor='#37648e',facecolor='#ebf4fa')
    ax.add_patch(box);ax.text(x+1.025,6.61,title,ha='center',fontsize=10,weight='bold')
    ax.text(x+1.025,6.34,detail,ha='center',fontsize=8)
    if j<4:ax.annotate('',xy=(x+2.27,6.55),xytext=(x+2.08,6.55),arrowprops=dict(arrowstyle='->',lw=1.7))
ax.text(.08,5.67,'Transversal 5-pair destructive logical Bell measurement',fontsize=11,weight='bold')
# Draw 5 pair circuit lines; each i has 2 rails
for i in range(5):
    y=5.12-i*.79
    ay=y+.16;by=y-.14
    ax.text(.09,ay,f'A{i+1}',fontsize=9,ha='left',va='center')
    ax.text(.09,by,f'B{i+1}',fontsize=9,ha='left',va='center')
    ax.plot([.55,5.85],[ay,ay],color='#243b53',lw=1.25)
    ax.plot([.55,5.85],[by,by],color='#243b53',lw=1.25)
    # control on A, target B
    ax.plot([1.70,1.70],[by,ay],color='#214f79',lw=1.4)
    ax.add_patch(Circle((1.70,ay),.057,facecolor='#214f79',edgecolor='#214f79'))
    ax.add_patch(Circle((1.70,by),.115,facecolor='white',edgecolor='#214f79',lw=1.3))
    ax.plot([1.59,1.81],[by,by],color='#214f79',lw=1.2)
    # H on A
    h=Rectangle((2.63,ay-.13),.38,.26,facecolor='#e1f0dc',edgecolor='#4d7545',lw=1)
    ax.add_patch(h);ax.text(2.82,ay,'H',ha='center',va='center',fontsize=10)
    # Both Z measurement boxes
    for y0 in (ay,by):
        m=FancyBboxPatch((3.77,y0-.12),.44,.24,boxstyle='round,pad=0.01',facecolor='#fff2d9',edgecolor='#a17a35',lw=1)
        ax.add_patch(m);ax.text(3.99,y0,'MZ',fontsize=8,ha='center',va='center')
    ax.plot([4.23,5.35],[ay,ay],color='#d05a44',lw=1.1,ls='--')
    ax.plot([4.23,5.35],[by,by],color='#d05a44',lw=1.1,ls='--')
    ax.text(5.42,ay,f'x{i+1}',va='center',fontsize=9)
    ax.text(5.42,by,f'z{i+1}',va='center',fontsize=9)
    # separator
    if i<4:ax.plot([.2,5.85],[y-.35,y-.35],lw=.35,color='#b6bec4',ls=':')
# Classical processing arrows
ax.annotate('',xy=(7.05,3.25),xytext=(5.85,3.25),arrowprops={'arrowstyle':'->','lw':2,'color':'#cc6343'})
bx=FancyBboxPatch((7.04,2.48),3.95,1.76,boxstyle='round,pad=.15',edgecolor='#357255',facecolor='#eff9ec',lw=1.3)
ax.add_patch(bx)
ax.text(9.02,3.94,'Classical syndrome and logical-bit decoder',ha='center',fontsize=10,weight='bold')
ax.text(9.02,3.54,'4 stabilizer parity checks:  H e',ha='center',fontsize=9)
ax.text(9.02,3.21,'15 nonzero syndromes -> unique single-pair flip',ha='center',fontsize=8.7)
ax.text(9.02,2.89,'Logical Bell bits: XOR of five x and five z',ha='center',fontsize=8.7)
ax.text(9.02,2.60,'Up to 2 flagged erased Bell pairs recoverable',ha='center',fontsize=8.4)
ax.text(.15,.55,'One pair: 1 CNOT + 1 H + 2 Z measurements.  Five pairs: 20 physical operations.  Cross-pair faults are NOT covered by the one-pair theorem.',fontsize=9)
for fmt in ('pdf','png'):
    fig.savefig(P/f'r15_transversal_bell.{fmt}',dpi=190,bbox_inches='tight',pad_inches=.12)
plt.close(fig)

fig,ax=plt.subplots(figsize=(8.3,4.55))
x=np.linspace(0,.19,250)
def f(p):return 10*p**2*(1-p)**3+70/9*p**3*(1-p)**2+10/3*p**4*(1-p)+22/27*p**5
ax.plot(x,x,label='Unencoded measurement',color='#4a667d',lw=1.8)
ax.plot(x,f(x),label='One [[5,1,3]] level',color='#1e7f69',lw=2.1)
th=(3-np.sqrt(6))/4
ax.axvline(th,ls='--',color='#c65c44',lw=1.4,label=f'Exact threshold = {th:.6f}')
ax.fill_between(x,0,.19,where=x<th,alpha=.06,color='green')
ax.set(xlabel='Physical Bell-pair site fault probability p',ylabel='Logical Bell-outcome fault probability',ylim=(0,.19),xlim=(0,.19))
ax.grid(alpha=.18);ax.legend(fontsize=9,loc='upper left')
fig.tight_layout()
for fmt in ('pdf','png'):fig.savefig(P/f'r15_exact_threshold.{fmt}',dpi=190)
plt.close(fig)

fig,ax=plt.subplots(figsize=(8.4,4.7))
for p0,label in [(4e-4,'p = 0.0004 (synthetic)'),(.01,'p = 0.01 (synthetic)'),(.10,'p = 0.10 (synthetic)'),(.14,'p = 0.14 (above threshold)')]:
    vals=[p0]
    for _ in range(4):vals.append(f(vals[-1]))
    ax.plot(range(len(vals)),np.maximum(vals,1e-30),'o-',label=label)
ax.set_yscale('log');ax.set_xticks(range(5));ax.set(xlabel='Concatenation depth',ylabel='Logical Bell-label error probability',ylim=(1e-30,1))
ax.grid(alpha=.18);ax.legend(fontsize=8.5)
fig.tight_layout()
for fmt in ('pdf','png'):fig.savefig(P/f'r15_concatenation.{fmt}',dpi=190)
plt.close(fig)
print('R15 figures generated:',[(x.name,x.stat().st_size) for x in P.glob('r15_*')])
