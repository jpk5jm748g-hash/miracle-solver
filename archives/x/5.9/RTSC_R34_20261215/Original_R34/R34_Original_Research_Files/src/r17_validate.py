#!/usr/bin/env python3
"""Independent numerical assertions for R17, no experimental claims."""
import json
import sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT/'src'))
import r17_thermodynamic as r17
p=ROOT/'results/r17_thermodynamic.json'
assert p.exists(), 'Run r17_thermodynamic.py first'
d=json.loads(p.read_text())
G=d['parameters']['g_eV'];Omega=d['parameters']['omega_eV'];U=d['parameters']['bare_local_U_eV']
# Coherent-state trial must match the exact square completion algebra.
for row in d['global_mode_coherent_trial']:
    V=row['V'];Q=row['charge_Q'];c=row['gaussian_mean_c']
    assert abs(Q/V-c)<1e-9
    assert abs(row['fixed_g_negative_per_cell_eV']+G*G/Omega*V*c*c)<1e-12
    assert abs(row['kac_negative_per_cell_eV']+G*G/Omega*c*c)<1e-12
    assert row['fixed_g_trial_E_per_cell_eV'] < row['kac_scaled_trial_E_per_cell_eV']
    assert row['screened_repulsion_sum'] < 50, 'Finite-range screened lattice sum excessive'
rows=d['global_mode_coherent_trial']
assert rows[-1]['fixed_g_trial_E_per_cell_eV'] < -100.
assert 0 < rows[-1]['kac_scaled_trial_E_per_cell_eV'] < 0.3
# Literal finite-width R15 Gaussian has O(L) charge and O(1/L) density energy.
for row in d['literal_fixed_width_global_mode']:
    L=row['L'];Q=row['canonical_trial_Q'];V=row['V'];S1=row['one_direction_gaussian_norm']
    assert abs(Q-L*S1*S1)<1e-11
    assert abs(row['phonon_energy_shift_per_cell_eV']+G*G/Omega*S1**4/L)<1e-12
    assert Q<=row['operator_rho_norm_upper_bound']
assert abs(d['literal_fixed_width_global_mode'][-1]['phonon_energy_shift_per_cell_eV']) < 0.01
# l1-normalized Gaussian plus Young contraction; evaluate independently on a random field.
rng=np.random.default_rng(17)
for L in (6,12):
    dd=np.minimum(np.arange(L),L-np.arange(L))
    r2=dd[:,None,None]**2+dd[None,:,None]**2+dd[None,None,:]**2
    w=np.exp(-r2/(2*0.85**2));w/=w.sum()
    field=rng.uniform(0,2,size=(L,L,L))
    rho=np.fft.ifftn(np.fft.fftn(w)*np.fft.fftn(field)).real
    assert np.sum(rho*rho) <= np.sum(field*field)*(1+2e-13)
for row in d['local_phonon_normalized_gaussian']:
    assert abs(row['w_l1']-1)<1e-13
    assert row['nearest_gaussian_overlap'] < row['w_l2sq']
    assert abs(row['induced_static_onsite_pair_attraction_eV']-2*G*G/Omega*row['w_l2sq'])<1e-13
    assert abs(row['residual_onsite_pair_repulsion_eV']+row['induced_static_onsite_pair_attraction_eV']-U)<1e-13
    assert abs(row['threshold_g_for_net_onsite_attraction_eV']**2*2*row['w_l2sq']/Omega-U)<1e-12
    assert row['vacuum_hopping_factor_at_existing_g'] >= row['vacuum_hopping_factor_at_threshold_g']
    assert 0<row['vacuum_hopping_factor_at_benchmark_coupling']<1
r=d['local_phonon_normalized_gaussian'][-1]
assert abs(r['w_l2sq']-0.03672892915666344)<1e-12
assert abs(r['residual_onsite_pair_repulsion_eV']-0.08401598195180524)<1e-12
assert abs(r['threshold_g_for_net_onsite_attraction_eV']-0.3621088222180129)<1e-11
# Counterexample: free Gaussian state has finite Drude but no ODLRO and K_T normal = 0.
for row in d['free_threeband_normal_diagnostic']:
    assert abs(row['one_spin_band_density']-0.64)<1e-12
    assert 0 < row['free_onsite_pair_eigen_max']<1
    assert abs(row['anisotropy_x_to_y']-16)<2e-12
    assert row['optical_D_y_eV']>0
    assert row['static_normal_Meissner_K']==0
last=d['free_threeband_normal_diagnostic'][-1]
assert abs(last['mu_eV']-0.784147576311063)<1e-9 if last['N']==256 else True
# Direct Schur compression proof on random PSD contractions.
for k in range(400):
    N=6
    Uc,_=np.linalg.qr(rng.normal(size=(N,N))+1j*rng.normal(size=(N,N)))
    Dc,_=np.linalg.qr(rng.normal(size=(N,N))+1j*rng.normal(size=(N,N)))
    a=Uc@np.diag(rng.uniform(0,1,N))@Uc.conj().T
    b=Dc@np.diag(rng.uniform(0,1,N))@Dc.conj().T
    P=a*b
    eigs=np.linalg.eigvalsh(P)
    assert eigs[0]>-2e-13 and eigs[-1]<1+2e-13
print('R17 PASS: thermodynamic coherent variational bounds; exact local polaron coefficients;')
print('Gaussian Young contraction; 400 Schur compression tests; 300 K free-band Drude/non-ODLRO benchmark.')
print('Actual fully screened superconducting phase, physical transverse K, and ambient-pressure material: NOT CLOSED.')
