"""Recreate V14 schematic and numerical diagnostics (not fabrication drawings)."""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Circle
from device_model_v5 import sites, labels
P=Path(__file__).resolve().parent
with (P/'gate_weights_v7.csv').open() as f:
    gates={(int(r['x']),int(r['y']),int(r['z'])):int(r['gate_terminal']) for r in csv.DictReader(f)}
fig,ax=plt.subplots(1,2,figsize=(9.4,4.35),gridspec_kw={'width_ratios':[1,1.3]})
colors=['#417eb5','#e0a344','#238b80','#9b659e']
a=ax[0]
for x,y,z in sites:
    if z!=0:continue
    i=sites.index((x,y,z)); p=labels[2*i]
    a.add_patch(Rectangle((x-.44,y-.44),.88,.88,facecolor=colors[p],edgecolor='white',lw=1.5))
    a.text(x,y+.10,f'{p}',ha='center',va='center',fontsize=11,color='white',weight='bold')
    a.text(x,y-.22,f'G{gates[x,y,z]}',ha='center',va='center',fontsize=8,color='white')
a.set(xlim=(-2.6,2.6),ylim=(-2.6,2.6),aspect='equal',xlabel='x / lattice spacing',ylabel='y / lattice spacing',title='Site/contact assignment, layer z = 0')
a.set_xticks(range(-2,3));a.set_yticks(range(-2,3));a.text(0,0,'hole',ha='center',va='center',fontsize=9)
a=ax[1];a.set(xlim=(0,10),ylim=(0,9));a.axis('off');a.set_title('Ideal quasistatic DC extraction circuit',fontsize=11)
a.add_patch(Rectangle((3.3,2.7),3.4,3.7,facecolor='#f1f4f8',edgecolor='#344054',lw=1.5))
a.text(5,4.65,'48 sites / 96 orbitals\n$H$ + fixed gates\n$\\Gamma=2$',ha='center',va='center',fontsize=10)
# driven reservoirs top/bottom; probes left/right
for p,x,y,xx,yy in [(0,5,6.4,5,7.4),(1,5,2.7,5,1.8),(2,3.3,4.55,1.25,4.55),(3,6.7,4.55,8.75,4.55)]:
    a.plot([x,xx],[y,yy],color=colors[p],lw=2); a.add_patch(Circle((x,y),.15,color=colors[p]));a.text(x+.19,y+.2,str(p),fontsize=10,color=colors[p],weight='bold')
a.text(5,7.72,'$v_0=\\pm t/2$',ha='center');a.text(5,1.42,'$v_1=\\mp t/2$',ha='center')
a.plot([1.25,1.25,3.95],[4.55,.65,.65],color='#344054',lw=1.5);a.plot([6.05,8.75,8.75],[.65,.65,4.55],color='#344054',lw=1.5)
a.add_patch(Rectangle((3.95,.4),2.10,.5,facecolor='white',edgecolor='#344054',lw=1.5));a.text(5,.65,'$R_L$ (DC)',ha='center',va='center',fontsize=10)
a.text(1.25,4.9,'$v_2$',ha='center');a.text(8.75,4.9,'$v_3$',ha='center')
a.text(5,8.47,'Both polarities: fixed DC probe potentials\n(ideal AC bypass, zero DC bypass current)',ha='center',va='center',fontsize=9,color='#344054')
fig.tight_layout();fig.savefig(P/'fig_blueprint_v14.png',dpi=200,bbox_inches='tight');plt.close(fig)
with (P/'loaded_device_v14.csv').open() as f:r=list(csv.DictReader(f));r=[x for x in r if np.isfinite(float(x['R_in_h_over_e2']))];r.sort(key=lambda x:float(x['R_in_h_over_e2']))
with (P/'static_phase_v14.csv').open() as f:s=list(csv.DictReader(f))
fig,ax=plt.subplots(1,2,figsize=(9,3.7))
R=np.array([float(x['R_in_h_over_e2']) for x in r]);pow=np.array([float(x['Pout_dimensionless']) for x in r]);ax[0].semilogx(R,pow/np.max(pow),'o-',color='#417eb5',ms=4);ax[0].axvline(3.5,color='#238b80',ls='--',label='fixed certified load 3.5');ax[0].set(xlabel='Load $R_L/(h/e^2)$',ylabel='Power / sampled maximum',ylim=(0,1.06));ax[0].legend(fontsize=8);ax[0].grid(alpha=.2)
v=np.array([float(x['site_phase_variance']) for x in s]);a=np.linspace(0,10,250);ax[1].plot(a,np.ones_like(a),color='#417eb5',label='static echo (exact)');ax[1].plot(a,(1+np.exp(-1.4*a))/2,color='#e0a344',label='independent passes (exact)');ax[1].scatter(v,[float(x['independent_pass_sample']) for x in s],color='#e0a344',marker='x');ax[1].set(xlabel='Site-phase variance',ylabel='Echo survival probability',ylim=(.45,1.05));ax[1].legend(fontsize=8);ax[1].grid(alpha=.2)
fig.tight_layout();fig.savefig(P/'fig_load_phase_v14.png',dpi=200,bbox_inches='tight');plt.close(fig)
