#!/usr/bin/env python3
"""R05: effective local-stochastic fault certificate and correlated-Gaussian bound.
Everything below is a declared synthetic scenario, NOT a verified experimental device.
Derived from authoritative cumulative R04 data, without recomputing or overwriting them.
"""
import csv
import json
import math
from pathlib import Path

ROOT=Path(__file__).resolve().parent.parent
DATA=ROOT/'data'
G=4                         # MAX incoming physical-fault locations per syndrome graph edge
W=1                         # MAX graph edges per physical fault: conditional design goal, NOT verified
R=1e-4                      # independent microscopic gate fault upper target
GAMMA=5.0                   # stochastic independent Pauli-jump total rate (1/s)
DT=1e-4                     # 100 microsecond syndrome cycle target
PRIOR_PILOT_V=.04           # prior R04 phase readout noise variance (rad^2)
K_SQ=3                      # T3 character squared norm, operator map <= 3
P_EDGE=4096                 # independent samples per local edge pilot (assumed)
PHASE_GAMMA=.2              # R04 max accumulated optical phase variance
DELTA_H=.01
DELTA_Q=.005
V_FIBER=200_000             # km/s from prior R04
ELLMAX=25                   # km
ALPHA=.2                    # dB/km
Q_BSM=.5
EFF_COMPONENT=.95


def p_total():
    p_micro=G*R**(1/W)       # exact theorem upper, NOT achieved physical calibration
    p_memory=-math.expm1(-GAMMA*DT)
    covariance_spectral=K_SQ*PRIOR_PILOT_V/P_EDGE
    p_gaussian=math.sqrt(2)*covariance_spectral
    return dict(microscopic=p_micro, memory=p_memory,
                gaussian=p_gaussian, gaussian_covariance_norm=covariance_spectral,
                total=p_micro+p_memory+p_gaussian)


def one_block_bound(d,T,lam):
    # Conditional bounded-degree detector graph: |V| <= 4d^2(T+2), Delta <= 6.
    NV=4*d*d*(T+2)
    return (6/5)*NV*(lam**d)/(1-lam)


def pick_distance(B,T,lam):
    for d in range(3,2001,2):
        prob=one_block_bound(d,T,lam)
        if B*prob <= DELTA_Q:
            return d, prob
    raise ArithmeticError('No certified d through 1999')


def generate():
    previous=json.loads((DATA/'results_r04.json').read_text(encoding='utf8'))
    errors=p_total()
    p=errors['total']
    lam=10*math.sqrt(p)
    assert lam<1, 'Local-stochastic path-count theorem cannot apply above p=1/100'
    coeff=-math.log(lam)
    eta_fiber=10**(-ALPHA*ELLMAX/10)
    eta_link=Q_BSM*eta_fiber*EFF_COMPONENT**8
    critical_eff=(float(0.099)/(Q_BSM*eta_fiber))**(1/8)
    rows=[]
    for old in previous['rows']:
        M=old['M_padded']
        B=old['max_logical_memory_blocks']
        deadline=old['fast_latency_s']
        rounds=math.ceil(deadline/DT)
        d,block_prob=pick_distance(B,rounds,lam)
        network_prob=B*block_prob
        p_link=max(P_EDGE,math.ceil(M*PRIOR_PILOT_V*K_SQ/PHASE_GAMMA))
        end_variance=M*PRIOR_PILOT_V*K_SQ/p_link
        phase_f=(1+math.exp(-end_variance/2))/2
        fidelity=max(0,phase_f-network_prob/(1-DELTA_H))
        mem_upper=B*2*d*d
        nv=4*d*d*(rounds+2)
        # Upper bound for a separate local pilot for every edge on every space-time decoder graph.
        # Each graph has <= 3|V| edges if degree <= 6; two sectors included in NV.
        pilot_edge_sample_count_upper=3*nv*B*P_EDGE
        row={
          'distance_km':old['L_km'],'links_padded':M,'original_optical_modes':old['total_optical_modes'],
          'original_heralded_memory_blocks':B,'original_deadline_s':deadline,
          'syndrome_period_s':DT,'syndrome_rounds':rounds,'code_distance_odd':d,
          'graph_vertices_upper_per_block':nv, 'single_block_logical_error_bound':block_prob,
          'all_memory_blocks_logical_error_bound':network_prob,
          'physical_memory_qubits_upper':mem_upper,
          'optical_pilots_per_link':p_link,'optical_end_phase_variance':end_variance,
          'phase_only_fidelity':phase_f,'conditional_Bell_fidelity_lower':fidelity,
          'local_edge_pilot_sample_count_upper':pilot_edge_sample_count_upper,
          'all_herald_success_lower':1-DELTA_H,
          'noise_fanout_w':W,'noise_cone_g':G,
        }
        assert row['all_memory_blocks_logical_error_bound']<=DELTA_Q
        assert row['conditional_Bell_fidelity_lower']>0.94
        assert d%2==1
        assert (d==3 or B*one_block_bound(d-2,rounds,lam)>DELTA_Q)
        rows.append(row)
    parameters={
      'qualification':'CONDITIONAL THEOREM / SYNTHETIC MODEL. All ring interface efficiencies, microscopic fan-out, syndrome measurement, Gaussian operator norm, swap reliability remain unverified hardware assumptions.',
      'gate_fault_rate_per_location_assumed':R,'physical_to_graph_witness_g':G,
      'physical_fault_fanout_w':W, 'storage_jump_rate_s_inverse':GAMMA,
      'syndrome_cycle_s':DT,'Gaussian_pilot_readout_variance_rad2':PRIOR_PILOT_V,
      'Gaussian_edge_pilots':P_EDGE, 'Gaussian_local_map_operator_norm_squared_upper':K_SQ,
      'p_effective_component_upper':errors,'p_local_stochastic':p,
      'lambda_path':lam,'exponential_decay_a':coeff,'phenomenological_sufficient_p_threshold':.01,
      'memory_logical_error_budget_all_blocks':DELTA_Q,'herald_failure_budget':DELTA_H,
      'illustrative_per_photon_four_component_efficiency':EFF_COMPONENT,
      'illustrative_elementary_true_herald_probability':eta_link,
      'illustrative_efficiency_required_for_p_at_least_0_099':critical_eff,
      'elementary_link_herald_target_from_R04':.099,
      'loss_alpha_db_per_km':ALPHA,'segment_length_km':ELLMAX,
      'elementary_BSM_probability':Q_BSM,
      'physical_fanout_and_per_edge_pilot_independence_certified':False,
      'underlying_3d_detector_graph_boundary_certified_for_an_actual_circuit':False,
      'composable_qkd_security_certified':False
    }
    results={'parameters':parameters,'rows':rows}
    (DATA/'results_r05.json').write_text(json.dumps(results,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
    fieldnames=list(rows[0].keys())
    with (DATA/'results_r05.csv').open('w',encoding='utf8',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=fieldnames)
        writer.writeheader();writer.writerows(rows)
    return results

if __name__=='__main__':
    result=generate()
    print(json.dumps({'constants':result['parameters'],'rows':result['rows']},indent=2))
