#!/usr/bin/env python3
"""R14 diagnostic figures (all are reduced-model theory, NOT material data)."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent.parent
FG=ROOT/'figures';FG.mkdir(exist_ok=True)
w=json.load(open(ROOT/'results/r14_ward_feedback.json'))
c=json.load(open(ROOT/'results/r14_coupled_eliashberg.json'))
Ns=np.array([q['N'] for q in w['bare_bubble']]); vals=np.array([q['bare_density_bubble_eV_inverse'] for q in w['bare_bubble']])
plt.figure(figsize=(6.3,3.4));plt.plot(Ns,vals,'o-',label='Bare Nambu density bubble')
plt.plot([Ns[0],Ns[-1]],[0,0],'--',label='Exact conserved $q=0,\\nu\\ne0$ response')
plt.xlabel('Electronic momentum nodes per direction');plt.ylabel(r'$\\chi_{\\rho\\rho}(0,i\\nu_1)$  (eV$^{-1}$)'.replace('\\\\','\\'))
plt.title('Ward test: finite superconducting gap needs a vertex');plt.grid(alpha=.25);plt.legend(fontsize=8);plt.tight_layout()
for ex in ['pdf','png']:plt.savefig(FG/f'r14_ward_density.{ex}',dpi=160)
plt.close()
fig,ax=plt.subplots(figsize=(6.3,3.35))
for row in c:
 tr=row['trace'];x=[r['iteration'] for r in tr];y=[max(1e-10,r['phi_max_meV']) for r in tr]
 label=('$\\mu^*=0$, coupled $Z,\\Phi$' if row['mu_star']==0 else '$\\mu^*=0.12$, screened Yukawa')
 ax.plot(x,y,'o-',ms=3.1,label=label)
ax.set_yscale('log');ax.set_xlabel('Fixed-point iteration');ax.set_ylabel('max $|\\Phi|$ (meV)')
ax.set_title('Same normal screened phonon, nonlinear mass feedback');ax.grid(alpha=.25);ax.legend(fontsize=9)
fig.tight_layout()
for ex in ['pdf','png']:fig.savefig(FG/f'r14_ZPhi_iter.{ex}',dpi=160)
plt.close(fig)
x=np.linspace(0,4,500);K=4*(1+4*x*x)/(10+4*x*x);Z=1+K/200;f=K-Z*np.hypot(1,x)
fig,ax=plt.subplots(figsize=(6.3,3.3));ax.plot(x,f,label='$K(x)-Z(x)\\sqrt{1+x^2}$')
ax.axhline(0,color='grey',lw=1,ls='--')
for i,r in enumerate(w['toy_disconnected_positive_roots']):
 ax.axvline(r,ls=':',alpha=.7,label=('nonzero exact root' if i==0 else None))
ax.set_xlabel('Dimensionless gap $x$');ax.set_ylabel('Self-consistent gap residual')
ax.set_title('Counterexample: a subcritical normal state and two finite-gap roots')
ax.legend(fontsize=8);ax.grid(alpha=.23);fig.tight_layout()
for ex in ['pdf','png']:fig.savefig(FG/f'r14_feedback_counterexample.{ex}',dpi=160)
plt.close(fig)
print('generated R14 figures')
