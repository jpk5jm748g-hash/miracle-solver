#!/usr/bin/env python3
"""R16 finite-model exact-data regression and analytic inequality checks.
Not a computer-assisted proof of thermodynamic superconductivity.
"""
import json,math,sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT/'src'))
from r16_finite_density import ham,SITES

def load(name):return json.loads((ROOT/'results'/name).read_text())
original=load('r16_pair_bound.json')
finite=load('r16_finite_density.json')
flux=load('r16_finite_density_flux.json')
cutoff=load('r16_flux_cutoff_control.json')
scan=load('r16_flux_scan.json')
assert len(original)==5 and len(finite)==5 and len(flux)==6 and len(cutoff)==6 and len(scan)==10
for r in original:
 assert r['PSD_negative_eigen_min'] > -1e-11
 assert 0<=r['eigen_pair_max']<=r['pair_trace']+2e-12<=r['exact_fermion_number_bound']+2e-12
 assert r['helicity_per_cell_eV'] <= r['fsum_diamagnetic_upper_bound_eV']+1e-10
 assert math.isclose(r['pair_order_eigen_per_orbital'],r['eigen_pair_max']/r['orbital_count'],rel_tol=1e-12)
for r in finite:
 assert r['pair_eig_min']>-1e-11
 assert 0<=r['pair_eigen_max']<=r['pair_trace']+1e-10<=r['bound_npair']+1e-10
 assert r['dim']== (r['phonon_cutoff']*(8 if r['Nup']==1 else 28)**2)
 assert math.isclose(r['pair_eigen_per_orbital'],r['pair_eigen_max']/8,rel_tol=1e-12)
for r in flux:
 assert r['bound_pass']
 assert r['normalized_twist_stiffness_eV_per_cell']<=r['fsum_upper_bound_eV_per_cell']+1e-10
for r in cutoff:
 assert r['D_twist_eV_per_cell']<=.084+1e-10
 assert (r['D_twist_eV_per_cell']<0 if r['phi_center']==0 else r['D_twist_eV_per_cell']>0)
assert len([s for s in scan if s['pairs']==1])==5
assert len([s for s in scan if s['pairs']==2])==5
for k in [1,2]:
 rr=sorted([r for r in scan if r['pairs']==k],key=lambda z:z['phi'])
 es=[r['F_eV'] for r in rr]
 assert (all(es[i]<es[i+1] for i in range(4)) if k==1 else all(es[i]>es[i+1] for i in range(4)))
# Half-flux unitary in (N_up,N_down)=(2,2) without superconducting anomalous order:
H0,B=ham(2,2,.055,.137)
H1,_=ham(2,2,.055,.637)
ss=np.array([(-1)**sum((bits>>i)&1 for i,s in enumerate(SITES) if s[-1]==1) for bits in B])
phase=np.repeat(np.kron(ss,ss),2)
resid=np.max(abs(H1-phase[:,None]*H0*phase[None,:]))
assert resid < 1e-12
# Exact pressure nonidentifiability: both volume scalar parameters are independent of H(V0):
a,b,V0=1.234,-.456,17.0
s=lambda V:a*(V-V0)+.5*b*(V-V0)**2
h=1.e-4
pchange=-(s(V0+h)-s(V0-h))/(2*h)
bchange=V0*(s(V0+h)-2*s(V0)+s(V0-h))/h**2
assert abs(pchange+a)<1e-10
assert abs(bchange-V0*b)<1e-6
results=dict(checks=['R15 full thermal 16x16 pair PSD and trace',
 'exact fermionic two-pair thermal positivity/canonical trace',
 'helicity f-sum upper bound at three Fock cutoffs',
 'five-point actual flux preference reversal',
 'two-pair exact half-flux holonomy',
 'pressure scalar-shift derivative test'],
 original_3D_pair_max_nph6=next(r['eigen_pair_max'] for r in original if r['nph']==6),
 original_3D_normalized_twist_nph6=next(r['helicity_per_cell_eV'] for r in original if r['nph']==6),
 thin_pair_density_2pairs_nph3=next(r['pair_eigen_per_orbital'] for r in finite if r['Nup']==2 and r['phonon_cutoff']==3),
 exact_half_flux_matrix_max_residual_eV=float(resid),
 pressure_shifts_analytically_verified=True,
 verdict='PASS for declared finite-dimensional tests only; ambient-pressure 300 K bulk superconductivity NOT CLOSED')
(ROOT/'results/r16_validation.json').write_text(json.dumps(results,indent=2))
print(json.dumps(results,indent=2))
