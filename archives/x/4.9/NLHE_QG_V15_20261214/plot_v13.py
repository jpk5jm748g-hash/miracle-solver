"""Recreate the numerical phase-transfer figure from the provided CSV."""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
p=Path(__file__).resolve().parent
x=np.genfromtxt(p/'phase_transfer_v13.csv',delimiter=',',names=True)
h=x['h']; d=x['total_bound_diagnostic']
fig,ax=plt.subplots(figsize=(5.6,3.2))
ax.loglog(h,d,'o-',label='Numerical integrated error diagnostic')
ax.loglog(h,0.00085*h**1.5,'--',label=r'Reference slope $h^{3/2}$')
ax.set_xlabel('Tangential momentum increment $h$ (dimensionless)')
ax.set_ylabel('Integrated absolute error (normalized)')
ax.grid(True,which='both',alpha=.25); ax.legend(fontsize=8)
fig.tight_layout(); fig.savefig(p/'fig_phase_transfer_v13.png',dpi=190); plt.close(fig)
