"""Numerical visualization only: finite Hermite-Galerkin scaled CGF."""
import csv
from collections import defaultdict
from pathlib import Path
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent.parent
by=defaultdict(list)
with (ROOT/'data'/'v7_spectral_galerkin.csv').open() as f:
    for r in csv.DictReader(f):
        by[int(r['Hermite_modes_per_site'])].append((float(r['theta']),float(r['K_projected'])))
fig,ax=plt.subplots(figsize=(7,4.2))
for d,points in sorted(by.items()):
    s=sorted(points);ax.plot([x for x,y in s],[y for x,y in s],'-o',markersize=3,label=f'{d} Hermite modes/site (numerical)')
import numpy as np
x=np.linspace(-1.2,1.2,250)
ax.plot(x,np.logaddexp(0,x)-np.log(2),'--',label='Independent-cycle exact')
ax.set_xlabel('Counting field theta')
ax.set_ylabel('Scaled cumulant generating function K(theta)')
ax.set_title('2x2 reset-cycle Bell localization; sigma=1, gamma=0.5')
ax.legend(fontsize=7);ax.grid(alpha=.2)
fig.tight_layout()
fig.savefig(ROOT/'figures'/'v7_scaled_cgf.pdf')
plt.close(fig)
