"""Plot exact analytic envelope; optional external Deepnote samples (no solver execution)."""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parents[1]
(root/'figures').mkdir(exist_ok=True)
eta=np.linspace(.001,1,1000)
fig,ax=plt.subplots(figsize=(6.1,3.7),layout='constrained')
for n in (1,2,3,5):
    g=2*n*eta
    p=np.minimum(np.minimum(g,2*n-g),n-n%2)/g
    ax.plot(eta,p,label=f'n = {n}')
ax.set(xlabel='Transmitted fraction (balanced leads)',ylabel='Maximum spin polarization',xlim=(0,1),ylim=(-.02,1.04))
ax.grid(alpha=.25); ax.legend(); fig.savefig(root/'figures/envelope.pdf'); plt.close(fig)
f=root/'verification/deepnote_results.json'
if f.exists():
    obj=json.loads(f.read_text()); a=np.asarray(obj.get('samples',[]))
    if a.ndim==2 and a.shape[1]==5:
        fig,ax=plt.subplots(figsize=(6.1,3.6),layout='constrained')
        ax.plot(a[:,0],a[:,2],label='Chirality +1'); ax.plot(a[:,0],a[:,4],label='Chirality -1',linestyle='--')
        ax.set(xlabel='Energy / hopping unit',ylabel='Longitudinal polarization'); ax.grid(alpha=.25); ax.legend()
        fig.savefig(root/'figures/helix.pdf'); plt.close(fig)
