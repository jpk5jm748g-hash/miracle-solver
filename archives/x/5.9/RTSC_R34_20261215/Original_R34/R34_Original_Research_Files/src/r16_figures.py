#!/usr/bin/env python3
"""R16 scientific figures from validated ED tables and analytic bounds."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent.parent
pairs=json.loads((ROOT/'results/r16_pair_bound.json').read_text())
finite=json.loads((ROOT/'results/r16_finite_density.json').read_text())
FIG=ROOT/'figures';FIG.mkdir(exist_ok=True)

r=sorted([d for d in pairs if d['g_eV']>0],key=lambda z:z['nph'])
x=[d['nph'] for d in r]
fig,ax=plt.subplots(figsize=(7.2,3.8))
ax.plot(x,[d['eigen_pair_max'] for d in r], 'o-', label=r'Leading eigenvalue $\lambda_{\max}(P)$')
ax.plot(x,[d['pair_trace'] for d in r], 's--', label=r'$\mathrm{Tr}\,P$')
ax.set_xlabel('Optical phonon Fock dimension')
ax.set_ylabel('Thermal on-orbital pair matrix')
ax.set_title(r'R15 exact $2\times2\times2$ canonical pair matrix at 300 K')
ax.legend(fontsize=9)
ax.grid(alpha=.3)
fig.tight_layout()
for ext in ['pdf','png']:fig.savefig(FIG/f'r16_pair_occupation.{ext}',dpi=160)
plt.close(fig)

fig,ax=plt.subplots(figsize=(7.2,3.8))
for n in [1,2]:
 rr=sorted([d for d in finite if d['Nup']==n],key=lambda z:z['phonon_cutoff'])
 ax.plot([d['phonon_cutoff'] for d in rr],[d['pair_eigen_per_orbital'] for d in rr], marker='o', label=f'Nup=Ndown={n}')
ax.set_xlabel('Optical phonon Fock dimension')
ax.set_ylabel(r'$\lambda_{\max}(P)/8$')
ax.set_title('Finite density, exact 300 K thermal pairing on a thin torus')
ax.legend()
ax.grid(alpha=.3)
fig.tight_layout()
for ext in ['pdf','png']:fig.savefig(FIG/f'r16_finite_density.{ext}',dpi=160)
plt.close(fig)

L=np.arange(2,21)
M=2*L**3
P=1/M
D=2*.042*2/L**3
fig,ax=plt.subplots(figsize=(7.2,3.8))
ax.loglog(L,P,'o-',label=r'Pair-eigenvalue density upper bound $1/(2L^3)$')
ax.loglog(L,D,'s--',label=r'Helicity bound $2t_xN_e/L^3$ (eV/cell)')
ax.set_xlabel('Cubic torus side length L')
ax.set_ylabel('Upper bound (respective units)')
ax.set_title('Fixed two-electron sector: no positive 3D bulk-limit certificate')
ax.legend(fontsize=8)
ax.grid(alpha=.3,which='both')
fig.tight_layout()
for ext in ['pdf','png']:fig.savefig(FIG/f'r16_finiteN_bound.{ext}',dpi=160)
plt.close(fig)
print('R16 created 3 two-format numerical/analytic figures.')

# Actual flux samples, not interpolated/synthetic points.
scan=json.loads((ROOT/'results/r16_flux_scan.json').read_text())
fig,ax=plt.subplots(figsize=(7.2,3.8))
for n in [1,2]:
 ss=sorted([d for d in scan if d['pairs']==n],key=lambda z:z['phi'])
 base=ss[0]['F_eV']
 ax.plot([d['phi'] for d in ss],[1000*(d['F_eV']-base) for d in ss],marker='o',label=f'Nup=Ndown={n}')
ax.set_xlabel(r'Electronic flux $\phi=\Phi/(h/e)$')
ax.set_ylabel(r'$F(\phi)-F(0)$ (meV)')
ax.set_title('300 K four-tool torus: pair number changes flux preference')
ax.legend()
ax.grid(alpha=.3)
fig.tight_layout()
for ext in ['pdf','png']:fig.savefig(FIG/f'r16_flux_finite_density.{ext}',dpi=160)
plt.close(fig)
print('R16 created 4 two-format numerical/analytic figures.')
