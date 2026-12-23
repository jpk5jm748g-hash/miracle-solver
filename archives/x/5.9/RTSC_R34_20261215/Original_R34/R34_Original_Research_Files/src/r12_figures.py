#!/usr/bin/env python3
"""Publication figures from the new R12 deterministic datasets."""
import json,math
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent.parent;F=ROOT/'figures';F.mkdir(exist_ok=True)
# Rank-one Coulomb response: only completed grid samples.
samples=json.load(open(ROOT/'results/r12_coulomb_threshold.json'))
samples += [json.loads(a) for a in open(ROOT/'results/r12_coulomb_bracket.jsonl') if a.strip()]
fig,ax=plt.subplots(figsize=(7.0,4.4))
for n in (32,48):
 r=sorted([x for x in samples if x['N']==n],key=lambda v:v['mu_star'])
 ax.plot([x['mu_star'] for x in r],[x.get('lambda_max',x.get('eigenvalue')) for x in r],marker='o',ms=4,label=rf'$N={n}$, $M=6$')
ax.axhline(1,linestyle='--',lw=1,label='pairing eigenvalue = 1')
ax.set(xlabel=r'Prescribed Coulomb pseudopotential $\mu^*$',ylabel=r'Leading finite-grid eigenvalue',title='R12 screened Gaussian pairing: Coulomb threshold and mesh sensitivity')
ax.legend();fig.tight_layout()
for ext in ('pdf','png'):fig.savefig(F/f'r12_coulomb_threshold.{ext}',dpi=175)
plt.close(fig)
# Relaxed phase curvature for local BCS comparator
rows=json.load(open(ROOT/'results/r12_twist_response.json'))
fig,ax=plt.subplots(figsize=(7.0,4.5))
for row in rows[-2:]:
 n=row['grid_N'];d=row['branches'];a=[v['A_rad'] for v in d]
 ax.plot(a,[v['K_frozen_per_band_eV'] for v in d],marker='o',label=f'frozen gap, {n}^3')
 ax.plot(a,[v['K_relaxed_per_band_eV'] for v in d],marker='s',label=f'relaxed gap, {n}^3')
for n in (96,128):
 fp=ROOT/f'results/r12_twist_critical_N{n}.json'
 if fp.exists():
  rr=json.load(open(fp))['branches']
  ax.plot([r['A_rad'] for r in rr],[r['K_relaxed_per_band_eV'] for r in rr],ls=':',lw=1)
ax.axhline(0,ls='--',lw=.8)
ax.set(xlabel=r'Peierls phase twist $A$ (rad)',ylabel='Per-band free-energy curvature (eV)',title='R12: internal-gap relaxation and positive-stiffness obstruction')
ax.legend(fontsize=9);fig.tight_layout()
for ext in ('pdf','png'):fig.savefig(F/f'r12_relaxed_flux_stiffness.{ext}',dpi=175)
plt.close(fig)
# Conservative global complex-strip electron integration theorem
cert=json.load(open(ROOT/'results/r12_continuum_certificate.json'))
a=cert['strip_width_rad'];cs=cert['static_prefactor_eV_inv'];cd=cert['dynamic_prefactor_eV_inv']
ns=np.linspace(128,2300,220)
rr=np.exp(-a*ns)
fig,ax=plt.subplots(figsize=(7,4.3))
ax.semilogy(ns,cs*rr/(1-rr),label='rigorous static susceptibility bound')
ax.semilogy(ns,cd*rr/(1-rr),label='rigorous dynamic correction bound')
ax.axhline(1e-3,ls='--',lw=1,label=r'$10^{-3}\,\mathrm{eV}^{-1}$ tolerance')
ax.set(xlabel='Quadrature nodes per transformed Brillouin-zone axis',ylabel=r'Uniform absolute error bound (eV$^{-1}$)',title='R12: rigorous but conservative continuum quadrature certificate')
ax.legend(fontsize=9);fig.tight_layout()
for ext in ('pdf','png'):fig.savefig(F/f'r12_continuum_error.{ext}',dpi=175)
plt.close(fig)
print('R12 plots generated')
