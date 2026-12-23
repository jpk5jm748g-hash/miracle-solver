import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle,Patch
from pathlib import Path
P=Path(__file__).parent
r=np.genfromtxt(P/'device_v5.csv',delimiter=',',names=True)
fig,(a,b)=plt.subplots(1,2,figsize=(9,3.7),gridspec_kw={'width_ratios':[1,1.3]})
colors=['#C58B2A','#667C91','#288C79','#5578B0']
for x in range(-2,3):
 for y in range(-2,3):
  if x==y==0:continue
  p=0 if x*x+y*y==1 else 1 if max(abs(x),abs(y))==2 else 2 if x>0 else 3
  a.add_patch(Rectangle((x-.43,y-.43),.86,.86,color=colors[p]))
a.set(xlim=(-2.6,2.6),ylim=(-2.6,2.6),aspect='equal',title='Two-layer annulus: one layer shown',xlabel='x / a',ylabel='y / a');a.set_xticks(range(-2,3));a.set_yticks(range(-2,3));a.legend(handles=[Patch(color=c,label=l) for c,l in zip(colors,['Inner','Outer','Probe 2','Probe 3'])],loc='upper center',bbox_to_anchor=(.5,-.16),ncol=2,frameon=False,fontsize=8)
b.plot(r['lambda'],r['c2_minus_c3'],marker='o',color='#345C86');b.set(xlabel='Gate-profile mixing parameter',ylabel='Quadratic voltage coefficient',title='Exact affine profile dependence');b.grid(alpha=.2);fig.tight_layout();fig.savefig(P/'fig_device_v5.png',dpi=190,bbox_inches='tight')
