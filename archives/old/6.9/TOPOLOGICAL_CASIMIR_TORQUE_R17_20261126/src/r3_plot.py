"""Vector figure: exact ring enhancement. No fitted data."""
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
r=Path(__file__).resolve().parent.parent/'figures';r.mkdir(exist_ok=True,parents=True)
t=np.linspace(0,0.40,600)
gamma=(1+2*t*t)/(1-t*t)**4
fig,ax=plt.subplots(figsize=(6.3,3.8))
ax.plot(t,gamma,label=r'Exact $\Gamma(t)=(1+2t^2)/(1-t^2)^4$')
ax.scatter([1/16,1/4],[(1+2*(1/16)**2)/(1-(1/16)**2)**4,(1+2*(1/4)**2)/(1-(1/4)**2)**4],marker='o')
ax.annotate(r'R3: 8 $\mu$m',xy=(1/16,(1+2*(1/16)**2)/(1-(1/16)**2)**4),xytext=(.09,1.12),arrowprops={'arrowstyle':'-'})
ax.annotate(r'R1: 2 $\mu$m',xy=(.25,(1+2*.25**2)/(1-.25**2)**4),xytext=(.265,1.36),arrowprops={'arrowstyle':'-'})
ax.set_xlabel(r'Ring-to-distance ratio $t=R/d$')
ax.set_ylabel(r'Static centerline Born factor $\Gamma(t)$')
ax.set_xlim(0,.4);ax.set_ylim(0.99,2.7)
ax.legend(loc='upper left',frameon=False)
ax.grid(alpha=.25)
fig.tight_layout();fig.savefig(r/'fig5_exact_ring_resummation.pdf');plt.close(fig)
