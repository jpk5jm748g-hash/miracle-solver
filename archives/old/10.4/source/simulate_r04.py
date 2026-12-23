#!/usr/bin/env python3
"""R04: reproducible synthetic resource certificates for nested repeater pooling.
All physical link and error parameters are assumptions, not measurements.
Uses exact rational ceiling steps for s,q,p, and a high-precision logarithm.
"""
from __future__ import annotations
import csv, json, math
from decimal import Decimal, localcontext, ROUND_CEILING
from fractions import Fraction
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
ROOT.joinpath('data').mkdir(exist_ok=True)
ROOT.joinpath('figures').mkdir(exist_ok=True)
P_LINK = Fraction(99, 1000)       # assumed guaranteed per-mode elementary-pair heralding probability
Q_SWAP = Fraction(1, 2)         # assumed BSM success, conditional output perfect
DELTA_HERALD = Fraction(1, 100)
DELTA_MEM = 0.005
ALPHA_DB_KM = .2
SPACING_KM = 25
SPEED_KM_S = 200_000
T_GATE = 1e-5
T_ELEM = 2 * SPACING_KM / SPEED_KM_S
GAMMA_PAULI = 5.0
DELTA_QEC = 0.001
PILOT_VAR = .04
PILOT_K_NORM2 = 3
PILOT_GAMMA = .2
L_LIST = [200, 1000, 10000, 1_000_000]


def ceil_frac(x: Fraction) -> int:
    return -(-x.numerator // x.denominator)


def allocation(M: int, s: Fraction) -> dict:
    assert M > 0 and (M & (M - 1)) == 0 and s > 1
    k = M.bit_length() - 1
    c = (s-1)**2 / (2*s)
    with localcontext() as ctx:
        ctx.prec = 85
        arg = Decimal(2*M) * Decimal(DELTA_HERALD.denominator) / Decimal(DELTA_HERALD.numerator)
        threshold = arg.ln() * Decimal(c.denominator) / Decimal(c.numerator)
        # Addition of one is conservative against boundary errors in displayed numeric certificates.
        Ktop = int(threshold.to_integral_value(rounding=ROUND_CEILING)) + 1
    K = [0] * (k + 1)
    K[-1] = Ktop
    for j in range(k-1, -1, -1):
        K[j] = ceil_frac(s * K[j+1] / Q_SWAP)
    m = ceil_frac(s * K[0] / P_LINK)
    total = M * m
    return {'s_num':s.numerator, 's_den':s.denominator, 's':float(s),
            'c':float(c), 'K':K, 'K_top':Ktop,
            'modes_per_link':m, 'total_modes':total,
            'k':k, 'M':M}


def optimum(M: int):
    candidates = (Fraction(i,100) for i in range(105, 251))
    return min((allocation(M,s) for s in candidates), key=lambda v:v['total_modes'])


def q_bound(h: int, p_phys: float) -> float:
    if h == 0:
        return p_phys
    return math.exp((2**h) * math.log(10*p_phys) - math.log(10))


def metrics(L: int) -> dict:
    N = math.ceil(L/SPACING_KM)
    M = 1 << (N - 1).bit_length()
    a = optimum(M)
    k = a['k']
    # Each stage j sends heralding data over a 2^j*spacing distance.
    t_fast = T_ELEM + (2*M - 2) * SPACING_KM / SPEED_KM_S + k*T_GATE
    cycles = math.ceil(t_fast/DELTA_QEC)
    B = 2*M*a['modes_per_link']  # including every memory-photon attempt before heralding
    C = B * cycles
    p_phys = 1-math.exp(-GAMMA_PAULI*DELTA_QEC)
    h = next(h for h in range(12) if C*q_bound(h,p_phys) <=DELTA_MEM)
    q_upper = q_bound(h,p_phys)
    P = math.ceil(M*PILOT_VAR*PILOT_K_NORM2/PILOT_GAMMA)
    gamma_eff = M*PILOT_VAR*PILOT_K_NORM2/P
    phase_visibility = math.exp(-gamma_eff/2)
    fidelity = (1-DELTA_MEM/(1-float(DELTA_HERALD))) * (1+phase_visibility)/2
    # Slower sequential fallback: E[T_j] <= (2/q)E[T_{j-1}] + ell*2^j/(q*v).
    elem_one = 1-(1-float(P_LINK))**math.ceil(math.log(M/float(DELTA_HERALD)) / (-math.log(1-float(P_LINK))))
    E_time = T_ELEM/elem_one
    for j in range(1,k+1):
        E_time = (2*E_time + (2**j)*SPACING_KM/SPEED_KM_S)/float(Q_SWAP)
    return {'L_km':L,'N_actual':N,'M_padded':M,'distance_envelope_km':M*SPACING_KM,
            's':a['s'], 's_num':a['s_num'], 's_den':a['s_den'], 'c':a['c'],
            'pool_top':a['K_top'],'pool_leaf':a['K'][0], 'pool_sizes':a['K'],
            'optical_modes_per_link':a['modes_per_link'], 'total_optical_modes':a['total_modes'],
            'parallel_stage_depth':k,'fast_latency_s':t_fast,
            'sequential_expected_upper_s':E_time,
            'max_logical_memory_blocks':B, 'QEC_period_s':DELTA_QEC,
            'physical_Pauli_prob_per_cycle':p_phys,'block_cycle_count':C,
            'QEC_concat_level':h,'qubits_per_memory':5**h,
            'total_phys_qubits_bound':B*5**h,
            'QEC_logical_failure_per_cycle_upper':q_upper,
            'network_memory_error_upper':C*q_upper,
            'pilot_vectors_per_link':P,'pilot_scalar_measurements':3*M*P,
            'phase_variance':gamma_eff,'phase_visibility':phase_visibility,
            'conditional_Bell_fidelity_lower':fidelity,
            'herald_success_lower':1-float(DELTA_HERALD),
            'fiber_velocity_s_per_km':1/SPEED_KM_S}


def generate():
    rows = [metrics(x) for x in L_LIST]
    constants = {
        'qualification':'Fully synthetic theorem certificates; ideal noiseless quantum local gates and syndrome extractions are assumed; not an experimental performance model.',
        'source_ring_eta_r01':.8586853544675356,
        'p_elementary_certified_min_assumed':float(P_LINK),
        'swap_success_q_assumed':float(Q_SWAP),
        'distance_per_segment_km':SPACING_KM,
        'fiber_attenuation_db_per_km':ALPHA_DB_KM,
        'failure_budget_herald':float(DELTA_HERALD),
        'failure_budget_QEC':DELTA_MEM,
        'per_physical_qubit_Pauli_rate_s_inverse':GAMMA_PAULI,
        'QEC_cycle_s':DELTA_QEC,
        'elementary_herald_time_s':T_ELEM,
        'classical_signal_velocity_km_s':SPEED_KM_S,
        'stage_BSM_processing_s':T_GATE,
        'Gaussian_pilot_noise_variance':PILOT_VAR,
        'T3_phase_character_squared':PILOT_K_NORM2,
        'max_pilot_variance':PILOT_GAMMA,
        'optimizer':'s exactly rational i/100, i=105..250; resource upper bound conservative rounding; exhaustive only over displayed grid, not all continuous s.'
    }
    (ROOT/'data'/'results_r04.json').write_text(json.dumps({'parameters':constants,'rows':rows},indent=2),encoding='utf-8')
    # CSV intentionally excludes vector-valued or detailed internal sequence fields.
    fields = [x for x in rows[0] if x!='pool_sizes']
    with (ROOT/'data'/'results_r04.csv').open('w',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=fields)
        writer.writeheader(); writer.writerows([{k:r[k] for k in fields} for r in rows])
    plt.rcParams.update({'font.size':10})
    fig,ax=plt.subplots(figsize=(8.8,4.8),dpi=160)
    x=np.array([r['L_km'] for r in rows],float)
    y=np.array([r['total_optical_modes'] for r in rows],float)
    ax.loglog(x,y,'o-',lw=2.0,markersize=6,label='Nested one-shot optical uses (assumed)')
    ax.set(xlabel='Requested end-to-end distance (km)',ylabel='Single batch optical mode uses',
           title='Polynomial-mode single-batch construction / synthetic, not hardware')
    ax.grid(True,which='both',alpha=.25)
    ax.legend()
    fig.tight_layout()
    fig.savefig(ROOT/'figures'/'resource_r04.pdf')
    fig.savefig(ROOT/'figures'/'resource_r04.png')
    plt.close(fig)

    fig,ax=plt.subplots(figsize=(8.8,4.8),dpi=160)
    ax.loglog(x,[r['fast_latency_s'] for r in rows],'o-',lw=2,label='Pooled ideal fast protocol, including classical heralds')
    ax.loglog(x,[r['sequential_expected_upper_s'] for r in rows],'s--',lw=2,label='Retry-on-failed-swap expectation upper bound')
    ax.loglog(x,x/SPEED_KM_S,':',lw=2,label='One-way causal propagation lower bound L/v')
    ax.set(xlabel='Requested end-to-end distance (km)',ylabel='Seconds',
           title='Causality-compatible latency: time versus spatial resource cost')
    ax.legend();ax.grid(True,which='both',alpha=.25)
    fig.tight_layout();fig.savefig(ROOT/'figures'/'latency_r04.pdf');fig.savefig(ROOT/'figures'/'latency_r04.png')
    plt.close(fig)

    print(json.dumps({'parameters':constants,'rows':rows},indent=2))
    return rows

if __name__=='__main__':
    generate()
