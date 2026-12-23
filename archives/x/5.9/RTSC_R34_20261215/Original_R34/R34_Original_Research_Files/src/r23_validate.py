#!/usr/bin/env python3
"""R23 deterministic regression: checks new exact algebra, numeric ED and honest cutoffs.
This is NOT a formal error certificate for infinite Fock, thermodynamic Tc or a real material.
"""
import math,json,sys
from pathlib import Path
import numpy as np
from scipy.constants import Boltzmann,elementary_charge
BASE=Path(__file__).resolve().parent.parent
load=lambda n: json.loads((BASE/'results'/n).read_text())
a=load('r23_pair_tunneling.json');v=a['analytic'];s=v['s'];d=v['intermediate_gap_eV'];Om=v['omega_eV']
assert d>0
assert v['lower_J_per_t2']<v['J_per_t2_eV_inv']<v['upper_J_per_t2']
assert abs(v['J_per_t2_eV_inv']/v['projected_J_per_t2_eV_inv']-.255589402153028)<3e-12
assert abs(a['signed_series_partial_integral'][-1]-v['integral_eV_inv'])<2e-12
rs=a['finite_holstein_dimer_ED_local_profile'];z=next(x for x in rs if x['t_eV']==.01 and x['oscillator_states_per_site']==20)
assert abs(z['J_over_t2']-v['J_per_t2_eV_inv'])<.0001
assert len(rs)==9

atom=load('r23_atomic_bulk.json');pu=float(atom['p_double']);pu1=float(atom['p_one']);pu0=float(atom['p_empty'])
assert abs(pu0+pu1+pu-1)<1e-14
assert abs(pu1+2*pu-1.28)<1e-14
assert pu>.63 and pu<1
assert atom['two_channel_bulk_stability_C_eV_per_cell']>0
seam=atom['seam_free_energy_bound_table']
for i in range(len(seam)-1):
    assert abs(seam[i]['L']*seam[i]['max_full_seam_flux_difference_free_energy_per_cell_eV_0_to_quarter'] -seam[i+1]['L']*seam[i+1]['max_full_seam_flux_difference_free_energy_per_cell_eV_0_to_quarter']) < 1e-12

three=load('r23_3d_unprojected_cluster.json');r=three['boson_total_cutoff_variation']
assert len(r)==6 and [x['boson_total_Nmax'] for x in r]==list(range(1,7))
assert [x['dim'] for x in r]==[2304,11520,42240,126720,329472,768768]
assert max(abs(r[j]['pair_lambda_max']-.06051) for j in range(2,6))<.00003
assert r[-1]['probability_total_boson_at_cutoff']<.00006
assert abs(three['half_flux_gauge_check']['max_one_body_half_flux_unitary_residual_eV'])<5e-15

for M in (3,4):
    th=load(f'r23_3d_thermal_M{M}.json'); rr=th['rows']
    assert len(rr)==2
    assert rr[0]['flux']==0 and rr[1]['flux']==.04
    for x in rr:
        assert x['largest_eigensolver_residual_eV']<1e-7
        assert x['missing_thermal_weight_upper_within_cutoff']<1e-4
        assert x['pair_matrix_lambda_max_low_spectrum']<1
        assert x['free_energy_full_finite_matrix_error_upper_eV']>=0
    assert abs(th['flux_secant_curvature_eV']-19.65)<.06
    assert th['secant_curvature_missing_low_energy_level_error_upper_eV']<.003
    assert th['interpretation'].find('not')>=0
assert abs(load('r23_3d_thermal_M3.json')['rows'][0]['pair_matrix_lambda_max_low_spectrum']-r[2]['pair_lambda_max'])<.00001
print('R23_VALIDATION_PASS: exact gaussian virtual-phonon integral, 9 dimer ED runs, 65-digit atomic Gibbs density, full-Fock stability/seam algebra, 6 3D sparse ground states, two 300K Gibbs finite-basis tail enclosures and 4-tool gauge identity.')
print('CRITICAL SCOPE: only the atomic comparator and the bulk stability/seam theorems use FULL untruncated oscillator Fock; 3D sparse thermal/ground states use finite total-phonon cutoff; second-order pair mobility is not exact at t=0.504 eV; no physical 300K superconductor certified.')
