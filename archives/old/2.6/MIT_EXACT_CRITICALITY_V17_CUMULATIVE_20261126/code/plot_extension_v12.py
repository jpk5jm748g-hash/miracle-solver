#!/usr/bin/env python3
"""V12 figures: illustrative deterministic quadrature, not certified intervals."""
import csv, math
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import ndtr
ROOT=Path(__file__).resolve().parent.parent
FIG=ROOT/'figures'; FIG.mkdir(exist_ok=True)
with (ROOT/'data/v12_annealed_rounding.csv').open() as f:curves=list(csv.DictReader(f))
with (ROOT/'data/v12_spatial_variance.csv').open() as f:rows=list(csv.DictReader(f))
fig, ax=plt.subplots(figsize=(8.3,4.35))
for rho in (0.0025,0.0625,1.0):
    pts=[d for d in curves if abs(float(d['rho'])-rho)<1e-8]
    x=np.array([float(p['mu']) for p in pts]); y=np.array([float(p['finite_mean_approx']) for p in pts]);
    (line,)=ax.plot(x,y,label=f'Finite L=4, rho={rho:g}',linewidth=1.6)
    ax.plot(x,[ndtr(-xx/math.sqrt(rho)) for xx in x],'--',linewidth=1.05,color=line.get_color(),alpha=.7)
ax.set_xlabel('Mean logistic strength $\\mu$');ax.set_ylabel('Annealed Bell-crossing success')
ax.set_ylim(-.02,1.02);ax.grid(alpha=.15);ax.legend(fontsize=8,loc='best')
fig.tight_layout();fig.savefig(FIG/'v12_annealed_rounding.pdf',bbox_inches='tight');fig.savefig(FIG/'v12_annealed_rounding.png',dpi=175,bbox_inches='tight');plt.close(fig)
fig,ax=plt.subplots(figsize=(8.3,4.35))
for rho in (.0025,.0625,1.0):
    pts=[r for r in rows if abs(float(r['rho'])-rho)<1e-8]
    ax.plot([int(p['L']) for p in pts],[float(p['common_mode_variance_lower_bound_approx']) for p in pts],'-o',label=f'rho={rho:g}')
ax.axhline(.25,ls='--',color='gray',label='Proved asymptotic total variance: 1/4')
ax.set_xticks([2,3,4]);ax.set_xlabel('Triangular rhombus side L');ax.set_ylabel('Common-mode variance contribution')
ax.set_ylim(0,.28);ax.grid(alpha=.15);ax.legend(fontsize=8)
fig.tight_layout();fig.savefig(FIG/'v12_spatial_variance.pdf',bbox_inches='tight');fig.savefig(FIG/'v12_spatial_variance.png',dpi=175,bbox_inches='tight');plt.close(fig)
print('V12 figures generated:',*(p.name for p in FIG.glob('v12*.pdf')))
