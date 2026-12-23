from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
r=json.loads((ROOT/'verification_v2.json').read_text())
plt.rcParams.update({'font.size':10,'axes.grid':True,'grid.alpha':.22,'figure.dpi':150})
fig,ax=plt.subplots(figsize=(6.2,3.4))
x=np.geomspace(.01,100,500)
for v in r['output_loss']:
    g,ki,gamma=v['g'],v['kappa_i'],v['gamma']
    k=x+ki; eta=x/(k+gamma)*4*g*g/(4*g*g+k*gamma)
    line,=ax.semilogx(x,eta,label=fr'$\kappa_i/g={ki:g},\ \gamma/g={gamma:g}$')
    ax.plot(v['kappa_e_opt']/g,v['eta'],'x',color=line.get_color(),ms=8,mew=1.5)
ax.set(xlabel=r'External extraction rate $\kappa_e/g$',ylabel='Useful output probability',ylim=(0,1.04));ax.legend(fontsize=8,loc='lower center',ncol=2);fig.tight_layout();fig.savefig(ROOT/'loss_optimum.pdf');plt.close(fig)
