"""Plot verified R5 finite resource comparison. Decimal plotting is illustrative."""
import json
import matplotlib.pyplot as plt
from pathlib import Path
r=json.loads(Path('verification_R5.json').read_text())['design']['all_candidates']
fig,ax=plt.subplots(figsize=(7.4,3.8),layout='constrained')
for l in sorted({a['ell'] for a in r}):
    v=sorted([a for a in r if a['ell']==l],key=lambda a:a['M'])
    ax.plot([a['M'] for a in v],[a['glo'] for a in v],'.-',label=f'Concatenation depth {l}')
a=r[0];ax.annotate('Certified optimal integer layout',xy=(a['M'],a['glo']),xytext=(2.1,.92),arrowprops={'arrowstyle':'->'},fontsize=9)
ax.set(xlabel='Parallel logical lanes $M$',ylabel=r'Normalized goodput $2\pi R$',xticks=range(1,9),ylim=(0,1.03))
ax.grid(alpha=.25);ax.legend(loc='lower left',fontsize=8);fig.savefig('resource_R5.pdf');plt.close(fig)
