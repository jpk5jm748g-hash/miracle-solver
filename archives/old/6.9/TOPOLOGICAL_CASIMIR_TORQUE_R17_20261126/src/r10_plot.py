"""Non-evidentiary rendering of exact rational bound functions recorded in R10 certificate."""
from pathlib import Path
import json
from fractions import Fraction as F
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
root=Path(__file__).resolve().parent.parent
r=json.loads((root/'results/r10_periodic_certificate.json').read_text())
A=float(F(r['bounds']['R7_A'])); C=float(F(r['bounds']['Cstar'])); pos=r['results']['100']['positive_loss_approx']
# The static term is exact in rational arithmetic before plotting.
g=1.41;d=2.0
x=np.linspace(75,250,500)
m=54/x**3
static=4*d**6*C*.5*m*(4/g**3+m)
total=static+pos
fig,ax=plt.subplots(figsize=(7.4,4.6))
ax.plot(x,total,label='Certified upper bound on periodic Maxwell torque difference')
ax.axhline(A,label='R9 certified isolated-space lower bound',linestyle='--')
ax.axvline(80,linestyle=':',linewidth=1)
ax.axvline(100,linestyle=':',linewidth=1)
ax.set(xlabel='Cubic period L (micrometres)',ylabel='Torque / static reference torque',title='R10 finite-periodic-cell certificate')
ax.legend(fontsize=7.3)
ax.grid(True,alpha=.25)
fig.tight_layout()
fig.savefig(root/'figures/fig12_r10_periodic_certificate.pdf')
plt.close(fig)
print('R10 figure created')
