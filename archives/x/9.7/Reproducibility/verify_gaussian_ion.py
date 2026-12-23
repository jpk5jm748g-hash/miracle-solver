#!/usr/bin/env python3
"""R51: analytic Gaussian finite-support smoothing bound and exact ion gauge transform diagnostics.
All quantities are MODEL quantities; no full-wave Maxwell / material / photon certification.
Inputs: archived, unchanged R49/R50 physical effective-model JSON.
"""
import json, math
from decimal import Decimal, localcontext
from pathlib import Path
import numpy as np
from scipy.constants import e, hbar
from scipy.special import erf
P=Path(__file__).resolve().parent
op=json.loads((P/'ac_control_optimized.json').read_text())
jet=json.loads((P/'jet_control.json').read_text())
base=json.loads((P/'final_verification.json').read_text())
v=np.asarray(op['control_nu_fraction'],dtype=float)
J=len(v);dt=op['T_seconds']/J;w=op['omega_ref_s_inv']
assert J==128 and abs(v.sum())<1e-11 and np.max(abs(v))<=1+1e-11
TV=float(abs(v[0])+np.abs(np.diff(v)).sum()+abs(v[-1]))
L=2*sum(abs(jet[k]) for k in ['sine_2_fourier_coefficient','sine_4_fourier_coefficient','sine_6_fourier_coefficient'])/abs(jet['sine_2_fourier_coefficient'])
mu=math.sqrt(2/math.pi)/float(erf(3/math.sqrt(2)))
C=w*L*TV*mu
base_inst=base['numerical_ideal_64syndrome_diamond_bound_12gates']
rows=[]
for ps in (1,2,3,5,10,14,15):
 sig=ps*1e-12
 d=C*sig
 rows.append({'sigma_ps':ps,'gate_waveform_error_bound':d,
              'extra_12gate_diamond_bound':24*d,
              'total_angular_plus_smooth_bound':base_inst+24*d,
              'remaining_all_other_errors':.01-base_inst-24*d})
smax=(.01-base_inst)/(24*C)
B=op['beta_max_V']*dt*np.r_[0,np.cumsum(v)]
Bmax=float(np.max(abs(B)))
# The compactly supported, even, positive Gaussian-cutoff mollifier preserves zero voltage area;
# its cumulative integral is positive-kernel averaging of the piecewise primitive B,
# hence its peak never exceeds Bmax.
r=jet['ion_packet_radius_over_a'];a=op['a_m']
gradh_max=2*r*r*(2+r)**2/(a*(1-r)**7)
Pmax=e*Bmax*gradh_max
width=7.7e-9
Pstd=hbar/(2*width)
# Turn the approximate floating-point zero-area constraint into an exactly zero
# integral in the mathematical pulse: store amplitudes as decimal rationals.
with localcontext() as ctx:
 ctx.prec=100
 original_dec=json.loads((P/'ac_control_optimized.json').read_text(),parse_float=Decimal)['control_nu_fraction']
 replacement_last=-sum(original_dec[:-1],Decimal(0))
 corrected_dec=list(original_dec[:-1])+[replacement_last]
 assert sum(corrected_dec,Decimal(0))==Decimal(0)
 correction_dec=replacement_last-original_dec[-1]
exact_pulse={'units':'fraction_of_beta_ref','duration_s':op['T_seconds'],
             'segments':len(corrected_dec),'amplitudes_decimal_exact':[str(q) for q in corrected_dec],
             'last_entry_correction_exact_decimal':str(correction_dec),
             'area_sum_exact_decimal':str(sum(corrected_dec,Decimal(0))),
             'induced_isometry_operator_error_bound':float(abs(correction_dec))*op['T_dimless']/len(v)*L,
             'note':'Defined as rational decimal amplitudes. Physical analog delivery remains unverified.'}
(P/'exact_ac_pulse.json').write_text(json.dumps(exact_pulse,indent=2))
areaerr=exact_pulse['induced_isometry_operator_error_bound']
portbudget=.01-base_inst-24*C*5e-12-24*areaerr
port_L1max=portbudget/(24*w*L)
assert TV>0 and C>0 and portbudget>0 and rows[4]['total_angular_plus_smooth_bound']<.01 and rows[6]['total_angular_plus_smooth_bound']>.01
# Independently confirm exact formula f'(z)=-2 (z^2-1)^2/z^7 numerically off singular axis.
for z in (1.01+0.003j,-0.995-0.006j,0.75+0.11j):
 deriv=-2/z**3+4/z**5-2/z**7
 folded=-2*(z*z-1)**2/z**7
 assert abs(deriv-folded)<1e-11
# Conservative tube derivative bound based on the actual analytic potential.
for a0 in (1,-1):
 for theta in np.linspace(0,2*math.pi,17):
  z=a0+r*np.exp(1j*theta)
  actual=abs(-2*(z*z-1)**2/(z**7))/a
  assert actual<=gradh_max*(1+1e-10)
result={
 'status':'R51 exact theorems established; R50 floating-point angular benchmark retained as numerical, not interval certified; full device NOT CLOSED',
 'R50_input_pulse_length':J,
 'exact_decimal_area_pulse_last_amplitude_correction':str(correction_dec),
 'exact_decimal_area_pulse_induced_gate_isometry_norm_bound':areaerr,
 'R50_exact_zero_sum_floating':float(v.sum()),
 'R50_T_seconds':op['T_seconds'],
 'total_variation_with_zero_endpoints':TV,
 'dimensionless_control_operator_norm_triangular_bound':L,
 'physical_ref_frequency_s_inv':w,
 'normalized_smooth_cutoff_Gaussian_first_moment_factor_at_most':mu,
 'smoothing_unitary_error_slope_per_second':C,
 'R50_baseline_12gate_instrument_numerical_bound':base_inst,
 'smooth_compact_kernel_support_radius_in_sigma':4,
 'smooth_compact_kernel_identically_one_radius_in_sigma':3,
 'Gaussian_smoothing_preserves_exact_integral_zero':True,
 'smoothing_preserves_peak_voltage':True,
 'smoothing_table':rows,
 'sigma_ps_max_for_angular_plus_smoothing_only':smax*1e12,
 'sigma_5ps_remaining_for_all_other_sources':portbudget,
 'sigma_5ps_max_additional_delivered_waveform_L1_error_seconds':port_L1max,
 'sigma_5ps_max_additional_delivered_waveform_L1_error_Vs':port_L1max*op['beta_max_V'],
 'sigma_5ps_bound_Lindblad_square_rate_s_inv_if_all_remaining_spent_on_bath':portbudget/(2*op['T_seconds']*12),
 'time_integral_beta_pulse_Vs':float(B[-1]),
 'peak_absolute_cumulative_beta_Vs':Bmax,
 'ion_tube_radius_m':r*a,
 'jet_potential_gradient_bound_on_tube_inv_m':gradh_max,
 'instantaneous_potential_gauge_momentum_shift_bound_kg_m_s':Pmax,
 'illustrative_harmonic_ground_1D_width_m':width,
 'illustrative_harmonic_ground_1D_momentum_standard_deviation_kg_m_s':Pstd,
 'ratio_of_ion_momentum_shift_bound_to_ground_state_sigma':Pmax/Pstd,
 'ion_gauge_exact_identity':'If B(t)=int_0^t beta(s) ds, G(t)=exp[-i e B(t) h(Y)/hbar], then G^* p G=p-e B(t) grad h(Y); at B(T)=0, G(T)=I; the kinetic term remains transformed at intermediate times.',
 'not_certified':['actual finite-electrode transfer waveform v_port(t)','ultrafast RF line bandwidth','time-dependent proton wavefunction including Micromotion','full 3D Maxwell metal / dielectric loss','photons/phonons','12 physical gates and 64-syndrome device','outward-rounded R50 full numerical verification']
}
(P/'verification_10.json').write_text(json.dumps(result,ensure_ascii=False,indent=2))
print(json.dumps({k:result[k] for k in ['total_variation_with_zero_endpoints','dimensionless_control_operator_norm_triangular_bound','smoothing_unitary_error_slope_per_second','sigma_ps_max_for_angular_plus_smoothing_only','sigma_5ps_remaining_for_all_other_sources','peak_absolute_cumulative_beta_Vs','jet_potential_gradient_bound_on_tube_inv_m','instantaneous_potential_gauge_momentum_shift_bound_kg_m_s']}, indent=2))
