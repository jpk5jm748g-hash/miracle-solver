import json,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
P=Path(__file__).resolve().parents[1];D=P/'data';read=lambda n:json.loads((D/n).read_text())
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':140})
x=np.arange(2);a=[read(f'r9_response_{d}_0.0005_0.002.json')['rows'] for d in [32,64]];fig,ax=plt.subplots(figsize=(6.5,2.9));w=.24
for i,(k,label) in enumerate([('fixed','Fixed leads'),('weighted','Weighted leads, work'),('shift_weighted','Shifted origin, work')]):ax.bar(x+(i-1)*w,[v[k]['work_gain_cm'] for v in a],w,label=label,color=['#54677a','#157a77','#9abbad'][i]);
ax.axhline(0,color='black',lw=.7);ax.set_xticks(x,['961 nodes','1921 nodes']);ax.set_ylabel('Normalized response (cm$^{-1}$)');ax.legend(fontsize=8,loc='upper left');ax.set_ylim(-12,82);fig.tight_layout();fig.savefig(P/'figures/r9_response.pdf');plt.close(fig)
r=read('r9_robust.json');fig,ax=plt.subplots(figsize=(6.5,2.7));
for cf,label in [('1','Reversible cooling'),('1/2','50% of reversible COP'),('1/4','25% of reversible COP')]:
 fs=[0,.025,.05,.1];v=[max(a['lower'] for a in r if a['feasible'] and a['cop_exact']==cf and abs(float(__import__('fractions').Fraction(a['shape_exact']))-f)<1e-8)*100 for f in fs];ax.plot(np.array(fs)*100,v,'o-',label=label)
ax.set_xlabel('Spatial modulation bound (%)');ax.set_ylabel('Certified surrogate lower bound (%)');ax.legend(fontsize=8);ax.grid(alpha=.15);fig.tight_layout();fig.savefig(P/'figures/r9_robust.pdf');plt.close(fig)
r=read('r9_tolerance.json');fig,ax=plt.subplots(figsize=(6.5,2.7));
for sig in [1e7,2e7,4.1e7]:
 a=[v for v in r if v['feasible'] and v['sigma']==sig];ax.plot([v['delta']*100 for v in a],[v['worst_gain_cm'] for v in a],'o-',label=f'$\\sigma={sig/1e7:g}\\times10^7$ S/m')
ax.set_xlabel('Common relative tolerance (%)');ax.set_ylabel('Worst required material gain (cm$^{-1}$)');ax.legend(fontsize=8);ax.grid(alpha=.15);fig.tight_layout();fig.savefig(P/'figures/r9_tolerance.pdf');plt.close(fig)
