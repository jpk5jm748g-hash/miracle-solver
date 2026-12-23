#!/usr/bin/env python3
"""R26 regression audit of actual computed outputs and analytic certificates."""
import json,math
from pathlib import Path
ROOT=Path(__file__).resolve().parent.parent
c=json.loads((ROOT/'results/r26_curvature_certificate.json').read_text())
assert len(c['certificates'])==2
for cert in c['certificates']:
    radius=float(cert['analytic_zero_free_disk_radius'])
    bd=float(cert['exact_Gibbs_to_Fock_cutoff_second_derivative_error_eV_per_flux2_upper'])
    J=float(cert['operator_derivative_bound_J_eV'])
    beta=float(cert['beta_eV_inverse'])
    assert 0<radius<1/(2*math.pi)
    assert beta*J*radius*math.exp(2*math.pi*radius)<math.log(1.5)
    assert bd<float(cert['rigorous_rounded_up_eV_per_flux2'])
for M in (1,2):
    x=json.loads((ROOT/f'results/r26_transverse_M{M}.json').read_text())
    row=x['row_data'][0]
    assert row['Hilbert_dim'] in (2304,11520)
    assert row['missing_thermal_weight_upper_within_cutoff']<1e-10
    assert 0<row['pair_lambda_max_low_spectrum']<1.
    assert x['transverse_finite_flux_secant_eV']>0
    assert x['gauge_invariance_check']['max_one_body_gauge_eigenvalue_shift_eV']<1e-12
k=json.loads((ROOT/'results/r26_kubo_check.json').read_text())
assert abs(k['current_mean_eV'])<1e-11
assert abs(k['finite_difference_rows'][-1]['deviation_from_Kubo_eV'])<1e-3
assert abs(k['exact_Lehmann_Kubo_curvature_eV']-20.5763952266)<1e-6
print('R26_ALL_ANALYTIC_INPUTS_AND_FINITE_MATRIX_VALIDATION_PASS')
