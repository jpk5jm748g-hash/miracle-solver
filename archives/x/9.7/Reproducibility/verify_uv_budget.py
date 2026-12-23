#!/usr/bin/env python3
"""R49 free-photon Gaussian UV vacuum tail, dissipative time budget, Gibbs and
readout benchmarks. Physical loss parameters NOT inferred from the electrostatic model.
"""
import numpy as np,json
from pathlib import Path
from scipy.constants import hbar,c,epsilon_0,k,h,pi,mu_0
from scipy.optimize import brentq
P=Path(__file__).resolve().parent
sensor=json.loads((P/'sensor_smooth.json').read_text())['results'][-1]
rf=json.loads((P/'finite_gap.json').read_text())['rows'][-1]
fr=np.array(rf['calibration']['Floquet_secular_fraction'])*1e9
residual=0.01-0.0081891093626
T_gates=[0.00017367714919259723,0.00034735429838519445]

def pground(T):return float(np.prod(-np.expm1(-h*fr/(k*T))))
Tmax=brentq(lambda t:2*(1-pground(t)**6)-residual,1e-7,0.01)
C=hbar/(4*pi*pi*epsilon_0*c)
rows=[]
for x in (0.,1.,2.,3.,4.):
 rows.append({'K_times_gaussian_length':x,'exp_tail_ratio':float(np.exp(-x*x))})
loss=[]
for T in T_gates:
 total=12*T
 loss.append({'gate_duration_s':T,'12_gate_total_s':total,
  'maximum_total_bounded_lindblad_square_rate_s_inv_if_all_residual_consumed':residual/(2*total),
  'actual_physical_rate_measured':False})
out={'Gaussian_Arad_free_Fock_vacuum_high_k_tail': 'sum_i ||A_i,|k|>K(x)|vac>||^2 = hbar/(4*pi^2*epsilon0*c*ell^2) exp(-ell^2 K^2)',
 'tail_prefactor_times_ell_squared_SI':float(C),
 'Gaussian_k_tail_dimensionless':rows,
 'R49_smooth_gap_ion_frequencies_Hz':fr.tolist(),
 'R49_Gibbs_pground_300K':pground(300.),
 'R49_passive_six_ground_temperature_upper_bound_K_if_all_remaining_error_budget':Tmax,
 'smooth_pickup_contrast_e':sensor['contrast_in_e'],
 'smooth_pickup_readout_sigma_e_if_remaining_entire_budget':sensor['sigmaQ_requirement_e_if_entire_remaining_budget_readout'],
 'R45_reference_residual_error_budget':residual,
 'gate_lindblad_budget':loss,
 'microwave_f_Hz':1e9, 'k_times_R30um':float((2*pi*1e9/c)*(30e-6)),
 'cannot_infer_material_epsilon_imag_or_sigma_from_static_fields':True,
 'photon_emission_probability_unconditionally_certified':False,
 'full_wave_mesh_certified':False,'device_99pct_certified':False}
(P/'uv_loss_budget.json').write_text(json.dumps(out,indent=2))
print('UV',rows,'RF kL',out['k_times_R30um'])
print('Gibbs',fr,Tmax,'readout',out['smooth_pickup_contrast_e'],out['smooth_pickup_readout_sigma_e_if_remaining_entire_budget'])
print('Lindblad',loss)
