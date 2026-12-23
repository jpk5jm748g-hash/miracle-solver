#!/usr/bin/env python3
"""Independent numerical audit of R50, explicitly not a materials/hardware certificate."""
import json,numpy as np
from pathlib import Path
from scipy.constants import e,hbar,pi,epsilon_0,electron_mass
from scipy.stats import norm
from scipy.linalg import norm as normm
from optimize_R50_one_port import setup
P=Path(__file__).resolve().parent
op=json.loads((P/'ac_control_optimized.json').read_text())
cv=json.loads((P/'ac_n20_crossvalidation.json').read_text())
a=json.loads((P/'ac_angular_residual.json').read_text())
qc=json.loads((P/'ac_quad_crosscheck.json').read_text())
d=json.loads((P/'coulomb_common.json').read_text())
J=json.loads((P/'jet_control.json').read_text())
u=np.array(op['control_nu_fraction']);assert abs(u.sum())<1e-10
assert np.max(abs(u))<=1+1e-12
assert op['zero_area_constraint_enforced']
for N in (6,12,20,30):
 ns,H0,K,Hh,ic,D=setup(N)
 assert normm(D@(H0+Hh)@D-(H0+Hh))<1e-11
 assert normm(D@K@D+K)<1e-11
 assert normm(H0-H0.conj().T)<1e-12
 assert normm(K-K.conj().T)<1e-12
 assert normm(Hh-Hh.conj().T)<1e-12
E=e**2/(4*pi*epsilon_0*1e-6)
omega=hbar/(electron_mass*(20e-6)**2);chi=E/(hbar*omega)
# Strict analytic high-m bound using m>=12 modified-Bessel comparison.
xi=.01;Z=2.;s=1.;R=20.;a_unit=1.
rho=(s+xi)/(R-a_unit);xx=pi*(R-a_unit-s-xi)/(2*Z)
Cm=(2*a_unit/Z)*rho**12/(1-rho)+(4*a_unit/Z)*np.sqrt(pi/(2*13*xx))*np.exp(-13*xx)/(1-np.exp(-xx))**2
assert Cm<5.3770e-16
freqtail=op['T_dimless']*chi*Cm
assert freqtail<7.317e-7
res30=next(q for q in a['results'] if q['N']==30)
cv30=next(q for q in cv['results'] if q['N']==30)
numerical_delta=cv30['code_error']+res30['bound_segment_cauchy_schwarz']+freqtail
instrument=24*numerical_delta
remaining=.01-instrument
assert instrument<.01 and remaining>0
assert qc['relative_discrepancy']<1e-11
assert abs(qc['quad_based_sum_segment_CS']-res30['bound_segment_cauchy_schwarz'])<1e-12
prep_noise_req=.20707799/(2*norm.isf(1-(1-remaining/2)**(1/6)))  # exact 64-outcome unhalved trace/diamond norm
loss_rate_req=remaining/(2*op['T_seconds']*12)
ion_bound=op['T_seconds']*e*op['beta_max_V']/hbar*J['upper_bound_abs_h_on_ion_packet']*np.mean(abs(u))
result={
 'status':'R50 conditional infinite-ANGULAR effective-Hamiltonian benchmark: numerical PASS; physical hardware NOT CLOSED',
 'retained_geometry':'Gaussian--T3--solid torus--Mobius and R47 annular Dirichlet source',
 'a_m':1e-6,'R_a_ratio':20,
 'max_beta_V':op['beta_max_V'],'source_AC_zero_mean_sum':float(u.sum()),
 'AC_control_max_fraction':float(np.max(abs(u))), 'N_segments':len(u),
 'gate_duration_s':op['T_seconds'],'twelve_gate_duration_s':12*op['T_seconds'],
 'coulomb_source_m2_common_coefficient':d['four_over_Z_angular_Fourier_coeff']['2'],
 'physical_static_Coulomb_contrast_and_common_even_both_present':True,
 'exact_ancilla_conjugacy_checked_on_finite_6_12_20_30':True,
 'max_source_radial_ratio':rho,'Bessel_x':xx,
 'upper_bound_sum_absolute_Fourier_m_ge_12':Cm,
 'Fourier_tail_unitary_bound':freqtail,
 'mode_N30_code_error_ordinary_float':cv30['code_error'],
 'mode_N30_residual_L1_bound_ordinary_float':res30['bound_segment_cauchy_schwarz'],
 'integrated_residual_analytic_and_independent_Gauss_quadrature_relative_difference':qc['relative_discrepancy'],
 'numerical_full_angular_code_error_upper_estimate':numerical_delta,
 'numerical_ideal_64syndrome_diamond_bound_12gates':instrument,
 'allowance_for_all_other_errors':remaining,
 'if_all_allowance_environment_only_total_bounded_Lindblad_square_rate_s_inv_max':loss_rate_req,
 'if_all_allowance_independent_gaussian_6_readouts_only_charge_noise_sigma_e_max':prep_noise_req,
 'ion_third_jet_angle_bound_if_confined_packet_radius_0_01a':ion_bound,
 'outward_rounded_interval_certificate_for_entire_floating_point_optimization':False,
 'actual_full_wave_3D_Maxwell_convergence':False,
 'Pauli_Fierz_photon_ion_radial_motional_dynamics_complete':False,
 'materials_and_ancilla_reset_readout_99percent_hardware_certification':False,
 'error_quantifier':'isometry norm for one ideal encoded data-ancilla gate; diamond/trace norm after 12 ideal local gate/reset/readout operations',
 'limitations':'Point ion source, fixed Bessel transverse mode, static Dirichlet conductor and mathematically ideal zero-area piecewise AC voltage; material frequency response, finite gap transfer, actual bandlimited waveform, motional state/photons/phonons not certified.'}
(P/'final_verification.json').write_text(json.dumps(result,indent=2))
print(json.dumps({k:result[k] for k in ('source_AC_zero_mean_sum','numerical_full_angular_code_error_upper_estimate','numerical_ideal_64syndrome_diamond_bound_12gates','allowance_for_all_other_errors','ion_third_jet_angle_bound_if_confined_packet_radius_0_01a')},indent=2))
