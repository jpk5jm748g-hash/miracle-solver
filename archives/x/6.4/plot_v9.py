from pathlib import Path
import json,numpy as np,matplotlib.pyplot as plt
P=Path(__file__).resolve().parent;j=json.loads((P/'results_v9.json').read_text())
fig,ax=plt.subplots(figsize=(7.2,3.5));tr=j['trace'];ax.plot([0]+tr['time'],[0]+tr['F'],lw=1.3);ax.set(xlabel='Time (natural units)',ylabel='Relative total energy',title='V8 pulse: source-port energy exchanges');ax.grid(alpha=.2);fig.tight_layout();fig.savefig(P/'v9_energy_trace.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(7.2,3.5));r=[x for x in j['volume_twist'] if x['twist']==0];x=[v['N'] for v in r];ax.plot(x,[100*v['eta_net'] for v in r],'-o',label='Net matter');ax.plot(x,[100*v['eta_port'] for v in r],'-s',label='Gross source port');ax.set(xlabel='Sites per side (a=1)',ylabel='Efficiency (%)',xticks=x,ylim=(0,105));ax.grid(alpha=.2);ax.legend(frameon=False);fig.tight_layout();fig.savefig(P/'v9_volume.pdf');plt.close(fig)
