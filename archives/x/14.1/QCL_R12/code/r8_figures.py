import json,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
from fractions import Fraction as F
P=Path(__file__).resolve().parents[1];D=P/'data';G=P/'figures'
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':140})
read=lambda n:json.loads((D/n).read_text())
fig,ax=plt.subplots(figsize=(6.8,3.2),layout='constrained')
for name,label,color in [('full','Full position operator','#173B63'),('off_diagonal','Off-diagonal drive','#108078'),('target_pair','Two target pairs','#C47824')]:
 for d,ls,marker in [(32,'--','o'),(64,'-','s')]:
  r=read(f'r8_response_{d}_24_0.54.json');v=[s for s in r['response'] if s['drive']==name];ax.plot([s['energy_meV'] for s in v],[s['gain_cm'] for s in v],ls,marker=marker,color=color,label=f'{label} ({r["grid"]})',ms=4)
ax.axhline(0,color='k',lw=.6);ax.set(xlabel='Photon energy (meV)',ylabel='Equivalent material gain (cm$^{-1}$)');ax.legend(fontsize=7,ncol=2,loc='lower left');ax.grid(alpha=.2);fig.savefig(G/'r8_response.pdf');plt.close(fig)
r=read('r8_robust.json');fig,ax=plt.subplots(figsize=(6.8,3),layout='constrained')
for c,label in [('1','Reversible COP'),('1/2','Half reversible'),('1/4','Quarter reversible')]:
 v=[]
 for d in sorted({F(a['error_exact']) for a in r}):
  q=[a['lower'] for a in r if F(a['error_exact'])==d and a['cop_exact']==c and a['feasible']];v.append((float(d)*100,max(q)*100 if q else np.nan))
 ax.plot(*np.array(v).T,marker='o',label=label)
ax.set(xlabel='Prescribed simultaneous relative error (%)',ylabel='Robust system WPE (%)',xticks=[0,1,2.5,5,10,15]);ax.axvspan(14.8,15.2,color='gray',alpha=.14);ax.annotate('No qualified design at 15%',(15,2.5),xytext=(8,3.55),fontsize=8,arrowprops={'arrowstyle':'->','lw':.7});ax.grid(alpha=.2);ax.legend(fontsize=8,loc='lower left');fig.savefig(G/'r8_robust.pdf');plt.close(fig)
r=read('r8_spatial.json')['thermal'];fig,ax=plt.subplots(figsize=(6.8,3),layout='constrained')
for k,color in [(3,'#AA472C'),(6,'#27597C')]:
 for f,ls in [(.25,'--'),(.5,'-.'),(1,'-')]:
  v=next(a for a in r if a['kp']==20 and a['mode']==24 and a['kz']==k and a['optical_shape_fraction']==f);ax.plot(np.linspace(-7,7,121),77+np.array(v['center_profile']),ls,color=color,label=f'$k_z$={k}, $f$={f}')
ax.set(xlabel='Transverse coordinate (micrometres)',ylabel='Frozen-source temperature (K)');ax.grid(alpha=.2);ax.legend(ncol=2,fontsize=8);fig.savefig(G/'r8_hotspot.pdf');plt.close(fig)
