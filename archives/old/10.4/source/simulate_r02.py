#!/usr/bin/env python3
"""Synthetic repeater-chain extension of quantum-communication R01.

Physics: loss-positive, untrusted real channel NOT certified. Ideal heralded Bell
pairs, deterministic perfect local Bell measurements, independently noisy
unwrapped Gaussian pilot readouts, simultaneous optical multiplexing.

All output under ../data and ../figures. Does not assert hardware performance.
"""
from __future__ import annotations
import csv
import json
from pathlib import Path
from math import ceil, exp, log, log1p, sqrt, pi
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Circle, Arc

ROOT = Path(__file__).resolve().parents[1]
DAT = ROOT / 'data'
FIG = ROOT / 'figures'
DAT.mkdir(exist_ok=True)
FIG.mkdir(exist_ok=True)

# Calculated values from original R01 ring theorem; link assumptions are R02's.
with open(DAT / 'results_r01.json', encoding='utf-8') as f:
    r01 = json.load(f)
print('R01 ring', r01['summary']['ring'])
R01_RING_P = float(r01['summary']['ring']['all_ring_on_power'])
ALPHA = 0.20
ELL_KM = 25.0
V_KM_S = 2.0e5
ETA_INTF = 0.390
ETA_ECHO = 10 ** (-0.25 / 10)
P_LINK = 10 ** (-ALPHA * ELL_KM / 10) * R01_RING_P * ETA_ECHO * ETA_INTF
DELTA = 0.01
PILOT_NOISE_V = 0.04 # rad^2 / independent measurement of ONE three-component phase vector
K_VECTOR = np.array([1, -1, 1], dtype=np.int64)
K_SQ = int(K_VECTOR @ K_VECTOR)
GAMMA = 0.20
SIGMA0_2 = 0.09
EPS_PHYS_Z = 0.004  # iid Z error on each stored physical memory qubit only
EPS_LOGICAL_TOTAL = 0.01



def repetition_length(N: int, eps: float = EPS_PHYS_Z,
                      logical_budget: float = EPS_LOGICAL_TOTAL) -> int:
    """Odd X-basis repetition length from an explicit iid-Z Chernoff bound.

    Requires perfect local encoding, syndrome measurements, corrections, and
    logical Bell operations. Counts <=2N potentially faulty code blocks.
    """
    if not (0 < eps < .5 and 0 < logical_budget < 1):
        raise ValueError('Requires eps in (0, .5) and logical_budget in (0,1)')
    rate = -log(2*sqrt(eps*(1-eps)))
    need = max(1, ceil(log(2*N/logical_budget)/rate - 1e-12))
    return need if need % 2 else need+1


def repetition_logical_failure_upper(N:int, r:int,eps: float =EPS_PHYS_Z) -> float:
    return min(1.0, 2*N*exp(r*log(2*sqrt(eps*(1-eps)))))


def repetition_binomial_tail(r:int,eps:float=EPS_PHYS_Z) ->float:
    from math import comb
    return sum(comb(r,k)*(eps**k)*(1-eps)**(r-k) for k in range((r+1)//2,r+1))

def binary_entropy(x: float) -> float:
    if x <= 0.0 or x >= 1.0:
        return 0.0
    return -(x * log(x, 2) + (1.0 - x) * log1p(-x) / log(2.0))


def modes_union(N: int, delta: float = DELTA, p: float = P_LINK) -> int:
    return max(1, ceil(log(N / delta) / (-log1p(-p))))


def modes_exact(N: int, delta: float = DELTA, p: float = P_LINK) -> int:
    # (1-(1-p)^m)^N >= 1-delta, rearranged with stable cancellation.
    target_perlink_fail = -np.expm1(log1p(-delta) / N)
    return max(1, ceil(log(float(target_perlink_fail)) / log1p(-p)))


def success_probability(N: int, m: int, p: float = P_LINK) -> float:
    perlink_fail = exp(m * log1p(-p))
    # stable for 0<perlink_fail<1 (which is always true for p in (0,1)).
    return exp(N * log1p(-perlink_fail))


def pilot_rounds(N: int, gamma: float = GAMMA, v: float = PILOT_NOISE_V, k_sq: int = K_SQ) -> int:
    return max(1, ceil(N * v * k_sq / gamma - 1e-12))


def residual_variance(N: int, P: int, v: float = PILOT_NOISE_V, k_sq: int = K_SQ,
                      prior_var: float | None = None) -> float:
    if prior_var is None:
        # Sample mean unbiased for any static phase vector; no Gaussian prior needed.
        return N * v * k_sq / P
    # This branch is under i.i.d. Gaussian prior, not the prior-free claim.
    return N * k_sq / (1 / prior_var + P / v)


def phase_metrics(N: int, P: int, prior_var: float | None = None) -> dict:
    variance = residual_variance(N,P, prior_var=prior_var)
    vis = exp(-variance / 2)
    ex = (1 - vis) / 2
    return {'residual_variance_rad2':variance, 'visibility':vis,
            'phase_basis_error':ex, 'ideal_dephasing_hash_fraction':1-binary_entropy(ex),
            'bell_fidelity':(1+vis)/2}


def direct_capacity(L_km: float) -> float:
    eta = 10 ** (-ALPHA*L_km/10)
    return -log1p(-eta) / log(2) if eta < 1 else float('inf')


def expected_max_slots(N: int, p: float = P_LINK, max_steps: int = 1200) -> float:
    """Survival-sum E max geometric(T1,...,TN). Truncation <=1e-13 for demo N."""
    lnq=log1p(-p)
    total=0.0
    for t in range(max_steps):
        qpow = exp(t*lnq)
        pr = -np.expm1(N * log1p(-qpow)) if qpow < 1 else 1.0
        total += pr
        if t>0 and pr < 1e-14: break
    return total


def fig_architecture():
    fig, ax = plt.subplots(figsize=(14,5.4))
    ax.set_xlim(0,14);ax.set_ylim(0,6);ax.axis('off')
    nodes=[1.05,3.55,6.05,8.55,11.05,13.15]
    labels=['Alice','Repeater 1','Repeater 2','Repeater 3','Repeater N-1','Bob']
    for i,(x,lab) in enumerate(zip(nodes,labels)):
        fc='#e9effa' if i in (0,len(nodes)-1) else '#ecf6ee'
        rect=FancyBboxPatch((x-.66,3.15),1.35,.77,boxstyle='round,pad=.1',lw=1.4,edgecolor='#3e5367',facecolor=fc)
        ax.add_patch(rect)
        ax.text(x,3.54,lab,ha='center',va='center',fontsize=9.5,weight='bold')
        if i>0:
            x0=nodes[i-1]+.70;x1=x-.74
            ax.plot([x0,x1],[3.53,3.53],color='#2569ad',lw=2.3)
            for yy in np.linspace(3.28,3.8,3):
                ax.plot([x0,x1],[yy,yy],color='#a6cae0',lw=.8,alpha=.9)
    ax.text(7.1,4.75,'Quantum repeater chain:  N = ceil(L / 25 km)',ha='center',fontsize=15,weight='bold')
    ax.text(7.1,4.34,'m(N) simultaneous heralded Bell-pair attempts per elementary link',ha='center',fontsize=10.5)
    ax.text(7.1,2.71,'Bell measurements at every internal memory node; Pauli-frame corrections sent over classical links',ha='center',fontsize=10)
    boxprops={'boxstyle':'round,pad=0.5','facecolor':'#fafafa','edgecolor':'#d5dfe9'}
    ax.text(2.65,1.25,'Solid torus / SiN rings\n3 periodic phases  =  T³',ha='center',va='center',fontsize=10.6,bbox=boxprops)
    ax.text(7.0,1.25,'Möbius swap echo\nD S D = det(D) S',ha='center',va='center',fontsize=10.6,bbox=boxprops)
    ax.text(11.3,1.25,'Gaussian simultaneous pilots\nP(N) ∝ N per link',ha='center',va='center',fontsize=10.6,bbox=boxprops)
    ax.text(7,-.06,'CONCEPT ONLY: ideal deterministic local Bell measurements; passive devices do not undo fiber loss.',ha='center',fontsize=9,color='#555')
    fig.savefig(FIG/'repeater_architecture_r02.pdf',bbox_inches='tight')
    fig.savefig(FIG/'repeater_architecture_r02.png',dpi=180,bbox_inches='tight')
    plt.close(fig)


def fig_success():
    N=np.unique(np.geomspace(1,1e5,230).astype(int))
    fig,ax=plt.subplots(figsize=(9.5,4.8))
    for m in [40,80,120]:
        ax.semilogx(N*ELL_KM,[success_probability(int(n),m) for n in N],label=f'Fixed m={m}',linewidth=1.7)
    ax.semilogx(N*ELL_KM,[success_probability(int(n),modes_union(int(n))) for n in N],label='Distance-adaptive m(N): >= 0.99',lw=2.7,color='black')
    ax.axhline(.99,color='gray',ls=':',lw=1)
    ax.set(xlabel='Total chain length L (km; formal extension)',ylabel='One-round global Bell-chain success probability',ylim=(-.01,1.02))
    ax.grid(which='both',alpha=.22);ax.legend(loc='center left',fontsize=8.6)
    fig.tight_layout();fig.savefig(FIG/'success_vs_distance_r02.pdf');fig.savefig(FIG/'success_vs_distance_r02.png',dpi=160);plt.close(fig)


def fig_resources():
    N=np.unique(np.geomspace(1,1e5,250).astype(int))
    ms=np.array([modes_union(int(n)) for n in N]); P=np.array([pilot_rounds(int(n)) for n in N])
    fig,ax=plt.subplots(figsize=(9.5,4.8))
    ax.loglog(N,ms,lw=2.3,label='Quantum attempts / link:  m = O(log N)')
    ax.loglog(N,P,lw=2.3,label='Parallel pilot readings / link:  P = O(N)')
    ax.loglog(N,N*ms,ls='--',lw=1.4,label='Network quantum attempts:  N m = O(N log N)')
    ax.loglog(N,3*N*P,ls='--',lw=1.4,label='Network scalar pilot readouts:  3 N P = O(N²)')
    code_r=np.array([repetition_length(int(n)) for n in N])
    ax.loglog(N,2*N*code_r,ls=':',lw=1.9,label='Physical quantum-memory qubits:  2 N r = O(N log N)')
    ax.set(xlabel='Number of elementary links  N',ylabel='Simultaneously available physical resources (counts)')
    ax.grid(which='both',alpha=.2);ax.legend(fontsize=8.7,loc='upper left')
    fig.tight_layout();fig.savefig(FIG/'resource_scaling_r02.pdf');fig.savefig(FIG/'resource_scaling_r02.png',dpi=160);plt.close(fig)


def fig_visibility():
    Ns=np.unique(np.geomspace(1,1e5,250).astype(int))
    phi_ctrl=np.array([phase_metrics(int(n),pilot_rounds(int(n)))['visibility'] for n in Ns])
    phi_fixed=np.array([phase_metrics(int(n),12)['visibility'] for n in Ns])
    phi_prior=np.exp(-.5 * Ns * K_SQ*SIGMA0_2)
    fig,axs=plt.subplots(1,2,figsize=(11.2,4.5))
    axs[0].semilogx(Ns,phi_ctrl,lw=2,label='P(N) phase-pilot scaling')
    axs[0].semilogx(Ns,phi_fixed,lw=2,label='Fixed P=12 pilots/link')
    axs[0].semilogx(Ns,phi_prior,lw=1.7,label='No dynamic compensation')
    axs[0].axhline(exp(-GAMMA/2),ls=':',lw=1.3,color='gray')
    axs[0].set(xlabel='Number of links  N',ylabel='Conditional Bell-pair phase visibility',ylim=(-.02,1.02));axs[0].grid(alpha=.2);axs[0].legend(fontsize=8)
    key_ctrl=np.array([phase_metrics(int(n),pilot_rounds(int(n)))['ideal_dephasing_hash_fraction'] for n in Ns])
    key_fixed=np.array([phase_metrics(int(n),12)['ideal_dephasing_hash_fraction'] for n in Ns])
    axs[1].semilogx(Ns,key_ctrl,lw=2,label='Adaptive pilots')
    axs[1].semilogx(Ns,key_fixed,lw=2,label='Fixed pilots')
    axs[1].set(xlabel='Number of links  N',ylabel='Ideal phase-only asymptotic hashing yield',ylim=(-.02,1.02));axs[1].grid(alpha=.2);axs[1].legend(fontsize=8)
    fig.suptitle('No Bell-swap errors, no phase slips, no memory decoherence (synthetic)')
    fig.tight_layout();fig.savefig(FIG/'phase_scaling_r02.pdf');fig.savefig(FIG/'phase_scaling_r02.png',dpi=160);plt.close(fig)


def test_monte_carlo():
    rng=np.random.default_rng(20261011)
    results=[]
    for N in [8,40,400]:
        m=modes_union(N)
        P=pilot_rounds(N)
        ph=phase_metrics(N,P)
        # Global no-failure frequency, one trial per chain round, 50000 trials.
        obs_s=(rng.random(50000) < success_probability(N,m)).mean()
        # Scalar Gaussian r_j from sample means is exact for any original phases.
        samples=50000
        ph_draw=rng.normal(0,sqrt(ph['residual_variance_rad2']),size=samples)
        v_obs=np.cos(ph_draw).mean()
        v_se=np.cos(ph_draw).std(ddof=1)/sqrt(samples)
        s_se=sqrt(success_probability(N,m)*(1-success_probability(N,m))/50000)
        results.append({'N':N,'m':m,'P':P,'success_probability_exact':success_probability(N,m),
                        'success_probability_MC':obs_s,'success_standard_error':s_se,
                        'visibility_exact':ph['visibility'],'visibility_MC':v_obs,
                        'visibility_standard_error':v_se,
                        'difference_in_MC_SE':(v_obs-ph['visibility'])/v_se})
    return results


def main():
    fig_architecture();fig_success();fig_resources();fig_visibility()
    lengths=[200,1000,10000,1000000]
    rows=[]
    for L in lengths:
        N=ceil(L/ELL_KM)
        m=modes_union(N)
        P=pilot_rounds(N)
        r=repetition_length(N)
        s=success_probability(N,m)
        ph=phase_metrics(N,P)
        uncalibrated=phase_metrics(N,1,prior_var=SIGMA0_2)
        rows.append({'length_km':L,'num_links_N':N,
                     'quantum_modes_per_link_m':m,'m_exact_minimal':modes_exact(N),
                     'pilot_vectors_per_link_P':P,'pilot_scalar_measurements_network':3*N*P,
                     'quantum_mode_attempts_network':N*m,'encoded_memory_qubits_network_upper':2*N*r,
                     'phase_repetition_code_length_r':r,
                     'iid_Z_physical_error':EPS_PHYS_Z,
                     'phase_code_failure_bound':repetition_logical_failure_upper(N,r),
                     'phase_code_failure_exact_union_bound':min(1.0,2*N*repetition_binomial_tail(r)),
                     'coded_bell_fidelity_lower_bound':(1-repetition_logical_failure_upper(N,r))*ph['bell_fidelity'],
                     'link_success_per_attempt_p':P_LINK,
                     'global_success_probability':s,'global_failure_probability':1-s,
                     'ideal_rounds_expected':1/s,'visibility_lowerbound':exp(-GAMMA/2),
                     'visibility_exact_mean_pilot':ph['visibility'],'phase_error_model':ph['phase_basis_error'],
                     'hash_yield_model':ph['ideal_dephasing_hash_fraction'],
                     'uncalibrated_visibility_ideal_prior':uncalibrated['visibility'],
                     'classical_min_oneway_latency_s':L/V_KM_S,
                     'elementary_two_way_heralding_floor_s':2*ELL_KM/V_KM_S,
                     'one_round_ideal_ebit_rate_hz_if_4kHz':s*V_KM_S/(2*ELL_KM),
                     'PLOB_direct_bits_per_mode':direct_capacity(L)})
    mc=test_monte_carlo()
    config=dict(date='2026-10-11',kind='SYNTHETIC IDEAL-MODEL ONLY',distance_model='N=ceil(L/25km)',
            attenuation_dB_km=ALPHA, elementary_link_km=ELL_KM,signal_velocity_km_s=V_KM_S,
            r01_ring_power_throughput=R01_RING_P,r01_local_swap_echo_power_throughput=ETA_ECHO,
            unspecified_interface_probability_factor=ETA_INTF,
            elementary_success_probability=P_LINK, target_global_failure_probability=DELTA,
            pilot_noise_per_threevector_observation_rad2=PILOT_NOISE_V,
            three_torus_winding_vector=K_VECTOR.tolist(), k_norm_sq=K_SQ,
            target_end_phase_variance_max=GAMMA, prior_illustrative_per_component_variance=SIGMA0_2,
            iid_Z_error_per_physical_stored_qubit=EPS_PHYS_Z, target_total_logical_error=EPS_LOGICAL_TOTAL,
            physical_assumptions=['heralded pure Bell link when successful', 'independent loss trials for all quantum modes','error-independent success postselection',
                                  'local deterministic noiseless Bell measurements', 'ideal quantum memories for at least local heralding time',
                                  'simultaneously acquired independent additive Gaussian UNWRAPPED pilot phase triples',
                                  'static unknown control phases during pilot and signal',
                                  'arbitrary correlated phase drift allowed across links only if local exact additive stationary phase readout exists',
                                  'classical postprocessing and delayed Pauli-frame transport permitted',
                                  'optional repetition code handles iid local physical Z flips using ideal encoding, syndrome gates and decoding',
                                  'no other phase/amplitude/gate/decoherence/side-channel errors'],
            limitations=['not hardware-qualified', 'not finite-key QKD', 'not actual infinite-distance communication',
                         'does not avoid light-speed delay', 'pilot energy grows O(N^2) total',
                         'R01 phase calibration covariance is distinct from simplified R02 i.i.d. pilot readout',
                         'assumed simultaneous three-component readout is not derived from R01 microring hardware'])
    blob={'config':config,'rows':rows,'monte_carlo':mc}
    (DAT/'results_r02.json').write_text(json.dumps(blob,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
    with (DAT/'results_r02.csv').open('w',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    print(json.dumps({'config_summary':{'p':P_LINK,'gamma':GAMMA},'rows':rows,'mc':mc},indent=2))
    return blob

if __name__=='__main__':main()
