#!/usr/bin/env python3
"""R08 reproducible synthetic resonance optimization and 4-geometry circuit ledger.
No real hardware performance is inferred from this model.
"""
import json
import math
from pathlib import Path
import numpy as np
from scipy.special import erfcx
from scipy.optimize import minimize_scalar
from scipy.integrate import quad

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'data'
DATA.mkdir(exist_ok=True)

# Two-port temporal coupled mode: total measured linewidth, material-loss ratio.
nu0 = 299792458.0 / 1550e-9
kappa = 2 * math.pi * 200e6  # rad/s
kappa_ratio_i_ext = 0.02
kappa_ext = kappa / (1.0 + kappa_ratio_i_ext)
kappa_i = kappa - kappa_ext
kappa_1 = kappa_ext / 2
kappa_2 = kappa_ext / 2
phase_diffusion_D = 2.0e6 # per s synthetic, affects visibility during pulse
phase_sd = 0.03 # rad, independent Gaussian phase error in each T3 controller
fibre_alpha = 0.2 # dB/km
segment_km = 25
eta_emit = 0.90
eta_convert = 0.85
eta_detector = 0.95
eta_two_rail_each = 0.995
q_BSM = 0.50
T2 = 0.366
tau = 250e-6


def B(x:float)->float:
    return math.sqrt(math.pi/2)*x*float(erfcx(x/math.sqrt(2)))


def resonance_drop(k1,k2,ki,delta=0):
    return k1*k2/(delta*delta+((k1+k2+ki)/2)**2)


def spectral_overlap(sigma):
    return B(kappa*sigma/2)


def gaussian_drop(sigma,k1=kappa_1,k2=kappa_2,ki=kappa_i):
    return resonance_drop(k1,k2,ki) * B((k1+k2+ki)*sigma/2)


def coherent_merit(sigma):
    return gaussian_drop(sigma)*math.exp(-phase_diffusion_D*sigma)

opt = minimize_scalar(lambda z: -coherent_merit(math.exp(z)),bounds=(math.log(.01e-9),math.log(10e-6)),method='bounded',options={'xatol':1e-13})
sigma_best = math.exp(float(opt.x))
eta_ring_peak = resonance_drop(kappa_1,kappa_2,kappa_i)
eta_ring_gauss = gaussian_drop(sigma_best)
vis_pulse = math.exp(-phase_diffusion_D*sigma_best)
coherent_opt=coherent_merit(sigma_best)
eta_reflection_bal = (kappa_i/kappa)**2
eta_intrinsic_bal = 1.0 - eta_ring_peak - eta_reflection_bal
kappa_1_matched=(kappa_ext+kappa_i)/2
kappa_2_matched=(kappa_ext-kappa_i)/2
eta_matched=resonance_drop(kappa_1_matched,kappa_2_matched,kappa_i)
r_matched = abs(1-2*kappa_1_matched/kappa)**2

# Exact common mode amplitude leakage for independently dispersed phase controllers.
# The signal mode u(theta) is orthogonal to the common-mode spurious excitation v at 120 degrees.
thetas=np.array([0,2*math.pi/3,4*math.pi/3])
phases_pi3=np.array([0,math.pi/3,2*math.pi/3])
leak_opt=(1-math.exp(-phase_sd*phase_sd))/3
leak_pi3=abs(np.mean(np.exp(1j*phases_pi3)))**2
suppression_ratio=leak_pi3/leak_opt

# Explicit stochastic Monte Carlo verification for the T3 exact Gaussian identity.
rng=np.random.default_rng(20261011)
Nmc=200000
noise=rng.normal(0,phase_sd,size=(Nmc,3))
amplitudes=np.mean(np.exp(-1j*(thetas[None,:]+noise)),axis=1)
leak_mc=float(np.mean(abs(amplitudes)**2))
leak_mc_se=float(np.std(abs(amplitudes)**2,ddof=1)/math.sqrt(Nmc))

# Verify spectral overlap analytical erfcx integral by direct quadrature.
x=kappa*sigma_best/2
B_direct=quad(lambda z: math.exp(-z*z/2)/(math.sqrt(2*math.pi)*(1+(z/x)**2)),-15,15,epsabs=3e-13,epsrel=2e-12)[0]
assert abs(B_direct-B(x))<2e-11
assert abs(r_matched) < 1e-28
assert eta_ring_peak<1 and eta_matched<eta_ring_peak
assert abs(leak_mc - leak_opt)<6*leak_mc_se
assert abs(coherent_merit(sigma_best) - max(coherent_merit(sigma_best*v) for v in [0.5,0.9,1,1.1,2.0]))<1e-10

eta_rail_echo=eta_two_rail_each**2
eta_per_photon=eta_emit*eta_convert*eta_detector*eta_rail_echo*eta_ring_gauss
s=q_BSM*(eta_per_photon**2)*10**(-fibre_alpha*segment_km/10)
A=math.exp(-tau/T2)
V_memory = s*(1+(1-s)*A)/((2-s)*(1-(1-s)*A))
expected_two_rounds=(3-2*s)/(s*(2-s))

# Direct channel benchmark: exact PLOB capacity -log2(1-10^(-alpha L/10)),
# shown in logarithmic coordinates for long distances (double underflow avoided).
segments=[]
for L in [200,1000,10000,1000000]:
    N=math.ceil(L/segment_km)
    m=math.ceil(math.log(N/0.01)/(-math.log1p(-s)))
    p_all=(1-(1-s)**m)**N
    # independent Gaussian pilot phases sigma^2=base_v/P, exact leakage per hop
    P=math.ceil(phase_sd**2/(-math.log1p(-3*0.01/N)))
    summed_leak=N*(1-math.exp(-phase_sd**2/P))/3
    # Exact end fidelity necessity for an independent phase-flip error per segment
    exact_perhop_target=(1-math.exp(math.log(1-2*.01)/N))/2
    segments.append({'distance_km':L,'segments':N,'parallel_modes_each_link':m,
                     'total_attempted_modes':N*m,'all_links_herald_probability':p_all,
                     'pilot_repetitions_each_link':P,'summed_T3_leakage_bound':summed_leak,
                     'logical_phase_error_target_for_fidelity_0_99':exact_perhop_target,
                     'minimum_one_way_classical_latency_s':L*1000/2e8})
    assert p_all>=0.99 - 5e-12
    assert summed_leak<=.01+5e-12

result={
 'metadata': {'description':'R08 synthetic input-output theory; not fabricated or experimentally certified',
              'author':'Mr.K','date':'2026-10-11', 'wavelength_nm':1550, 'linewidth_Hz':kappa/(2*math.pi)},
 'inputs': {'kappa_total_rad_s':kappa,'kappa_external_rad_s':kappa_ext,'kappa_internal_rad_s':kappa_i,
            'internal_to_external_ratio':kappa_ratio_i_ext,'phase_diffusion_per_s':phase_diffusion_D,
            'T3_residual_phase_std_rad':phase_sd,'fibre_alpha_db_km':fibre_alpha,
            'segment_km':segment_km,'eta_emit':eta_emit,'eta_convert':eta_convert,
            'eta_detect':eta_detector,'eta_each_rail_crossing':eta_two_rail_each,
            'q_BSM':q_BSM,'T2_s':T2,'clock_period_s':tau},
 'optimum': {'resonance_detuning_rad_s':0.0, 'balanced_external_port_couplings_rad_s': [kappa_1,kappa_2],
             'optimal_gaussian_sigma_s':sigma_best,'loaded_Q':nu0/(kappa/(2*math.pi)),
             'linewidth_nm':(1550e-9)**2/(299792458.0)*(kappa/(2*math.pi))*1e9,
             'peak_drop_eta':eta_ring_peak,'gaussian_spec_acceptance':spectral_overlap(sigma_best),
             'gaussian_averaged_drop_eta':eta_ring_gauss,
             'packet_phase_visibility':vis_pulse,'coherent_drop_merit':coherent_opt,
             'balanced_reflection_probability':eta_reflection_bal,
             'balanced_intrinsic_loss_probability':eta_intrinsic_bal,
             'perfect_reflection_cancel_matched_drop_eta':eta_matched,
             'perfect_reflection_cancel_residual_reflection':r_matched,
             'matched_intrinsic_loss':1-eta_matched},
 'T3': {'optical_phases_rad':thetas.tolist(),'baseline_phases_pi3':phases_pi3.tolist(),
        'baseline_pi3_common_noise_leakage':leak_pi3,
        'optimal_120deg_gaussian_phase_leakage':leak_opt,
        'suppression_ratio':suppression_ratio,'suppression_db':10*math.log10(suppression_ratio),
        'Monte_Carlo_N':Nmc,'Monte_Carlo_leakage':leak_mc,'Monte_Carlo_standard_error':leak_mc_se},
 'link': {'single_photon_optical_eta_except_fiber':eta_per_photon,
          'two_photon_true_herald_s':s,'two_link_exact_memory_visibility':V_memory,
          'mean_two_link_completion_s':expected_two_rounds*tau},
 'distances':segments,
 'proof_obligations': ['hardware-specific Maxwell scattering and chip roughness','tested converter quantum process matrix',
 'true device dark herald rate','full fault-tolerant gadget threshold for ion QEC',
 'finite-key composable security','finite resource infinite distance impossible for true erasure',
 'resources scale with distance, light travel time lower bound']
}
(DATA/'r08_resonance_results.json').write_text(json.dumps(result,indent=2))
print(json.dumps({'sigma_ns':sigma_best*1e9,'ring_peak':eta_ring_peak,'gaussian_eta':eta_ring_gauss,
 'phase_vis':vis_pulse,'coherent_merit':coherent_opt,'T3leak':leak_opt,'suppression_db':10*math.log10(suppression_ratio),
 'true_herald':s,'Vmem':V_memory,'reflec_bal':eta_reflection_bal,
 'eta_matched':eta_matched,'link_table':segments},indent=2))
