#!/usr/bin/env python3
"""R07 deterministic, reproducible two-arm repeater/verification model.
This is an explicitly synthetic device model, not a quantum-hardware measurement.
"""
import math, json, csv, pathlib
from math import comb
P=pathlib.Path(__file__).resolve().parent.parent
Q=284
ell_km=25.0
alpha_db_km=0.2
period_s=250e-6
T2_s=.366
q_bsm=.5
p_read=.01
r_native=1e-5
D_dark_hz=100.0
window_s=5e-9
sigma2=.02
conversion_err=.001
p_dark_total_bound=2 * D_dark_hz*window_s
cases={
    'reference_like_synthetic': {'eta_emit':.2,'eta_convert':.265,'eta_filter':.5,'eta_detect':.25},
    'high_efficiency_target': {'eta_emit':.5,'eta_convert':.8,'eta_filter':.8,'eta_detect':.6},
    'stretch_target': {'eta_emit':.7,'eta_convert':.9,'eta_filter':.9,'eta_detect':.8},
}

def true_herald_p(case):
    e=math.prod(case.values())
    return q_bsm*e**2*10**(-alpha_db_km*ell_km/10)

def exact_wait_visibility(p,dt=period_s,T2=T2_s):
    a=math.exp(-dt/T2)
    # Use expm1 to reduce cancellation for very small p
    den=(2-p) * (p + (1-p)*(-math.expm1(-dt/T2)))
    return p*(1+(1-p)*a)/den

def exact_mean_max_rounds(p):
    return (3-2*p)/(p*(2-p))

def read_tail(R,e=p_read):
    assert R%2 == 1
    return sum(comb(R,k)*e**k*(1-e)**(R-k) for k in range(R//2+1,R+1))

def verification_bound(R,r=r_native,Q_v=Q):
    return min(1., comb(Q,2)*r*r + R*Q_v*r +4*read_tail(R))

def hashing_lower(F):
    if F<=.25:
        return 0.
    ps=[F]+[(1-F)/3]*3
    H=-sum(x*math.log2(x) for x in ps if x>0)
    return max(0.,1-H)

rv={str(R): {'syndrome_majority_error_upper': 4*read_tail(R),
             'syndrome_data_fault_upper':R*Q*r_native,
             'first_stage_double_fault_upper': comb(Q,2)*r_native*r_native,
             'total_decoding_error_bound':verification_bound(R)} for R in range(1,16,2)}
rows=[]
for name, cc in cases.items():
    p=true_herald_p(cc)
    V=exact_wait_visibility(p)
    false_bound=p_dark_total_bound/(p+p_dark_total_bound)
    mean_time=period_s*exact_mean_max_rounds(p)
    raw_rate=q_bsm/mean_time
    # Two links can each have a conversion Pauli fault, a false herald, or a verifier fault.
    # The phase term is the exact two-link Gaussian Z dephasing error probability.
    e_wait=(1-V)/2
    e_phase=(1-math.exp(-sigma2))/2
    e_ver=verification_bound(3)
    union=min(1.,e_wait+e_phase+2*false_bound+2*conversion_err+2*e_ver)
    F_lower=max(0.,1-union)
    row={'name':name,'eta_emit':cc['eta_emit'],'eta_convert':cc['eta_convert'],
         'eta_filter':cc['eta_filter'],'eta_detect':cc['eta_detect'],
         'p_true_herald_per_trial':p,'herald_rate_s_minus1':p/period_s,
         'mean_wait_one_link_s':period_s/p,
         'mean_both_links_ready_s':mean_time,
         'swap_success_rate_upper_s_minus1':raw_rate,
         'V_mem_exact':V,'p_memory_dephasing':e_wait,
         'false_herald_fraction_upper':false_bound,
         'pair_event_error_upper':union,
         'pair_Bell_fidelity_lower':F_lower,
         'hashing_yield_lower_Bell_diagonal_iid_asymptotic':hashing_lower(F_lower)}
    rows.append(row)
res={
 'model_status':'SYNTHETIC PARAMETER STUDY. No fabricated hardware, observed rate, or finite-key security claim.',
 'input': {'elementary_link_km':ell_km, 'fiber_loss_db_per_km':alpha_db_km,
           'attempt_period_s':period_s,'coherence_T2_s':T2_s,
           'linear_optics_two_click_BSM_probability':q_bsm,
           'detector_dark_rate_hz':D_dark_hz,'detector_time_window_s':window_s,
           'two_detectors_dark_herald_bound':p_dark_total_bound,
           'Gaussian_residual_phase_variance_per_link_rad2':sigma2,
           'converter_fault_per_link':conversion_err,
           'native_fault_probability_per_location':r_native,
           'syndrome_classical_readout_flip_probability':p_read,
           'native_gate_locations_per_R06_four_check_round':Q,
           'verification_quantum_fault_locations_per_round_upper':Q},
 'verification_round_bounds':rv, 'cases':rows,
 'formulae':{
  'true_herald':'q_BSM * (eta_emit * eta_convert * eta_filter * eta_detect)^2 * 10^(-alpha * ell/10)',
  'memory_visibility':'p*(1+(1-p)*exp(-tau/T2))/((2-p)*(1-(1-p)*exp(-tau/T2)))',
  'first_two_links_ready_mean_rounds':'(3-2p)/(p*(2-p))',
  'noisy_syndrome_failure':'C(284,2)*r^2 + R*Q_v*r + 4*BinomialUpperTail(R, p_read)',
  'two_link_union_error':'(1-Vmem)/2 + (1-exp(-sigma2))/2 + 2*false_fraction + 2*conversion_err + 2*verifier_error',
 },
}
(P/'data/results_r07.json').write_text(json.dumps(res,indent=2)+'\n')
with (P/'data/results_r07.csv').open('w', newline='') as fh:
    wr=csv.DictWriter(fh,fieldnames=list(rows[0]));wr.writeheader();wr.writerows(rows)
with (P/'data/verifier_r07.csv').open('w',newline='') as fh:
    names=['R','syndrome_majority_error_upper','syndrome_data_fault_upper','first_stage_double_fault_upper','total_decoding_error_bound']
    wr=csv.DictWriter(fh,fieldnames=names);wr.writeheader()
    for R,x in rv.items():wr.writerow({'R':R,**x})
print('R07 reproducible computation')
for x in rows:
    print(x['name'], 'p=',f'{x["p_true_herald_per_trial"]:.10g}', 'V=',f'{x["V_mem_exact"]:.10g}',
          'F>=',f'{x["pair_Bell_fidelity_lower"]:.10g}', 'rate=',f'{x["swap_success_rate_upper_s_minus1"]:.10g}')
print('verification optimum in 1..15 odd rounds:', min(rv,key=lambda R:rv[R]['total_decoding_error_bound']))
