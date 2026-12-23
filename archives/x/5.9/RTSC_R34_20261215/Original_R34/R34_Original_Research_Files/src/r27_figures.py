#!/usr/bin/env python3
"""R27: generate only labelled analytic or reproducibly computed scientific plots.
No photographs, mock experiments or material identification.
"""
from pathlib import Path
import math, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.constants import Boltzmann, elementary_charge
ROOT=Path(__file__).resolve().parent.parent
out=json.loads((ROOT/'results/r27_thermal_variational.json').read_text())
F=ROOT/'figures';F.mkdir(exist_ok=True)

r=out['R21_Wick_trial']
x=np.array([v['N'] for v in r]);d=np.array([v['exact_parent_LF_thermal_Bose_trial_difference_eV_per_cell'] for v in r]);
fig,ax=plt.subplots(figsize=(7,3.7))
ax.plot(x,d*1000,'o-',label='Parent-Hamiltonian LF+Bose trial (Wick energy)')
ax.axhline(-16.410245,linestyle='--',label='R21 projected BCS stationary functional')
ax.set_xlabel('Electronic Brillouin grid N per direction')
ax.set_ylabel('SC trial minus normal trial (meV/cell)')
ax.set_title('300 K: distinct variational functionals are not identical')
ax.legend(fontsize=7)
ax.grid(alpha=.25);fig.tight_layout()
for ext in ['pdf','png']:fig.savefig(F/f'r27_variational_Wick_comparison.{ext}',dpi=180)
plt.close(fig)

p=.64;g=.32;om=.3;W2=1.
nb=1/math.expm1(om/(Boltzmann*300/elementary_charge))
hmin=math.exp(-4*(g/om)**2*(2*nb+1))
V=np.array([v['V'] for v in out['canonical_trial']]);lam=np.array([v['coherent_full_Fock_pair_lambda_lower'] for v in out['canonical_trial']])
fig,ax=plt.subplots(figsize=(7,3.8))
ax.plot(V,lam,'o-',label='Full-Fock coherent trial: rigorous pair eigenvalue LOWER bound')
ax.plot(V,p*np.ones_like(V),'--',label='Number-dephased trial: exact pair eigenvalue')
ax.set_xlabel('Active electronic orbitals V')
ax.set_ylabel('Largest on-orbital pair-correlation eigenvalue')
ax.set_title('Fixed M/V=0.64, 300 K; these are TRIAL states, not equilibrium results')
ax.grid(alpha=.3);ax.legend(fontsize=7)
fig.tight_layout()
for ext in ['pdf','png']:fig.savefig(F/f'r27_coherence_vs_dephasing.{ext}',dpi=180)
plt.close(fig)

Tk=np.linspace(0,650,251)
from scipy.special import gammaln
ht=-p*np.log(p)-(1-p)*np.log1p(-p)
fig,ax=plt.subplots(figsize=(7,3.8))
ax.plot(Tk,1000*(Boltzmann/elementary_charge)*Tk*ht,label=r'$k_B T H(0.64)$ (exact thermodynamic trial entropy gap)')
ax.scatter([300],[1000*(Boltzmann/elementary_charge)*300*ht],zorder=3,label='300 K')
ax.set_xlabel('Temperature (K)');ax.set_ylabel('Free-energy excess of coherent Dicke trial (meV/site)')
ax.set_title('Exact entropy penalty: dephased paired trial has lower free energy')
ax.grid(alpha=.3);ax.legend(fontsize=8);fig.tight_layout()
for ext in ['pdf','png']:fig.savefig(F/f'r27_entropy_penalty.{ext}',dpi=180)
plt.close(fig)

# Exact thermal LF displacement expectation for the R21 Gaussian profile.
t0=np.array(r[-1]['hopping_zero_temp_vacuum_eV']);s=(g/om)**2*(r[-1]['W2']-np.array(r[-1]['bond_overlaps']))
TT=np.linspace(0,900,350);tf=[]
for T in TT:
    nb=0 if T==0 or om/(Boltzmann*T/elementary_charge)>700 else 1/math.expm1(om/(Boltzmann*T/elementary_charge))
    tf.append((np.exp(-2*s*nb)-1)*100)
tf=np.array(tf)
fig,ax=plt.subplots(figsize=(7,3.8))
for i,v in enumerate('xyz'):ax.plot(TT,tf[:,i],label='Direction '+v)
ax.axvline(300,linestyle='--',label='300 K')
ax.set_xlabel('Temperature (K)');ax.set_ylabel('Thermal phonon correction to LF trial hopping (%)')
ax.set_title('Untruncated Bose trace; not a dynamical exact hopping')
ax.grid(alpha=.3);ax.legend(fontsize=8);fig.tight_layout()
for ext in ['pdf','png']:fig.savefig(F/f'r27_Bose_hopping_correction.{ext}',dpi=180)
plt.close(fig)
print('R27_FIGURES_GENERATED 4 PDF and 4 PNG (analytic or code-derived only)')
