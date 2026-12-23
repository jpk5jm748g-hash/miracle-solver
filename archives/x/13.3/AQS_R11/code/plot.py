from pathlib import Path
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parents[1]; data=root/'data'
r=list(csv.DictReader((data/'end_to_end.csv').open())); a=[x for x in r if x['observable']=='Z0']
fig,ax=plt.subplots(figsize=(6.6,3.25),layout='constrained')
t=[float(x['time']) for x in a]
for col,name,ls in [('synthetic_true_error','Synthetic true error','o-'),('LR_confidence_bound','Local LR envelope','s-'),('global_confidence_bound','Global envelope','^--')]:ax.semilogy(t,[float(x[col]) for x in a],ls,label=name,markersize=4)
ax.set(xlabel='Evolution time (inverse angular-frequency unit)',ylabel='Absolute observable error');ax.grid(alpha=.25);ax.legend(frameon=False,fontsize=9);fig.savefig(data/'certificate_plot.png',dpi=240);plt.close(fig)
