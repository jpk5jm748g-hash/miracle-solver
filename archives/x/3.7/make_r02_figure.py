import json, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
r=json.load(open('results_r02.json')); f,ax=plt.subplots(1,2,figsize=(9.1,3.5),layout='constrained')
rr=[x for x in r['full_cycle'] if x['work_out']>0]
ax[0].semilogx([x['t'] for x in rr],[x['recovery'] for x in rr],'o-',label='Optimal recovery')
ax[0].axhline(1,ls='--',label='Reversible limit');ax[0].set(xlabel=r'$\Gamma t$ per stroke',ylabel='Recovery fraction',ylim=(0,1.04));ax[0].legend(fontsize=8);ax[0].grid(alpha=.25)
rr=r['partial'];ax[1].semilogx([x['t'] for x in rr],[x['apparent'] for x in rr],'o-',label='Partial ratio');ax[1].axhline(1,ls=':',label='Unity');ax[1].axhline(1.463453175,ls='--',label='Reversible limit');ax[1].set(xlabel=r'$\Gamma t$',ylabel=r'$W/(0.3\varepsilon)$',ylim=(.45,1.52));ax[1].legend(fontsize=8);ax[1].grid(alpha=.25)
f.savefig('finite_rate.pdf');plt.close(f)
