#!/usr/bin/env python3
"""R43 exact analytic bounds evaluated from source coefficients and zero-area control.
Physical model restrictions are explicitly retained in JSON report.
"""
import json,numpy as np
from pathlib import Path
from scipy.constants import hbar, electron_mass as me, elementary_charge as e,epsilon_0,pi
R=Path(__file__).resolve().parent
control=json.loads((R/'control_optimization.json').read_text())
r42=json.loads((R/'verification_04.json').read_text())
box=json.loads((R/'box_poisson.json').read_text())['runs'][-1]
u=np.array(control['controls'])
assert abs(sum(u))<1e-12
Omega=hbar/(me*(20e-6)**2)
TV=abs(u[0])+sum(abs(np.diff(u)))+abs(u[-1]); A=max(abs(u))
sigma=30e-12;tau=10e-12
# L1 smoothing of zero-extended BV step (Gaussian), compact cutoff, and exact-zero-area smooth correction
err_gaussian=2/np.sqrt(pi)*Omega*sigma*TV
err_cutoff=2*np.sqrt(2)*Omega*tau*A
err_area=np.sqrt(2)*Omega*A*(2*sigma/np.sqrt(2*pi)+2*tau)
resid=control['opnorm_difference']
per_gate=resid+err_gaussian+err_cutoff+err_area
all12=12*per_gate
assert all12<0.01
c=np.array([box['c1_real'],box['c3_real']])
b=np.array([r42['box_harmonics_k0_6'][str(k)][0] for k in (1,3)])
num=abs(c[0]*b[1]-c[1]*b[0]);d=np.linalg.norm(b)
min_resid=num/d
voltage_ratio=-np.dot(c,b)/np.dot(b,b) # v = e V / E_C
EC=e*e/(4*pi*epsilon_0*1e-6)
result={'model':'Reference three-level control and SAME 3D ideal Dirichlet-cube electrostatic BVP; these are not one self-consistent Maxwell-Pauli-Fierz apparatus',
'gaussian_mollification':{'step_zero_area':float(np.mean(u)),'TV_zero_extended':TV,'max_abs_control':A,'stddev_gaussian_s':sigma,'compact_cutoff_edge_s':tau,'time_gap_angular_Hz_units':Omega,
    'error_base_opnorm':resid,'error_gaussian_analytic_bound':err_gaussian,'error_compact_cutoff_analytic_bound':err_cutoff,'error_zero_area_analytic_bound':err_area,'per_entangler_norm_bound':per_gate,'twelve_entangler_ideal_other_ops_total_bound':all12,'conservative_all_plus_probability_lower':1-all12,
    'smooth_bump_area_restoration':'u_ac=chi_tau*(G_sigma*u_step)-c*b(t), c=integral(chi*G*u); b smooth compactly supported interior with integral1.'},
'same_box_two_harmonic_single_control_constraint':{'screened_c1':c[0],'screened_c3':c[1],'graded_face_b1':b[0],'graded_face_b3':b[1],'optimized_dimensionless_boundary_voltage_v':voltage_ratio,'optimized_voltage_volts':voltage_ratio*EC/e,'min_Euclidean_two_mode_residual_over_EC':min_resid,'relative_to_screened_c1_c3_norm':min_resid/np.linalg.norm(c),'type':'exact algebra for any real v conditional on computed matrix elements; finite difference coefficients not rigorous interval enclosures'},
'shielding':'Grounded complete perfectly conducting inner shell forbids static ancilla-position-dependent electron field in connected exterior (Dirichlet uniqueness), whereas no closed shell cannot suppress source-free harmonic RF field on an entire open electron region unless it vanishes on the whole connected vacuum.'}
(R/'gaussian_boundary.json').write_text(json.dumps(result,indent=2))
print(json.dumps(result,indent=2))
