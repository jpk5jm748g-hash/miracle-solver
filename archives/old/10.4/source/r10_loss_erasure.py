#!/usr/bin/env python3
"""R10: exact-link no-go, time/loss optimum, and concatenated five-qubit erasure model.
All inputs are declared synthetic; no experimental device parameters are measured.
This script checks symbolic identities with sympy, numerical exact recurrences, and an
ideal pooled Bell-swap tree. The [[5,1,3]] decoder and every gate are assumed perfect.
"""
import math, csv, json, os, sys
from pathlib import Path
from decimal import Decimal, getcontext
from fractions import Fraction
import sympy as sp
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parent.parent
DATA=ROOT/'data'; FIG=ROOT/'figures'
DATA.mkdir(parents=True,exist_ok=True); FIG.mkdir(parents=True,exist_ok=True)
getcontext().prec=100

def f(p):
    return 10*p**3-15*p**4+6*p**5

def f_decimal(p):
    return p**3*(Decimal(10)-Decimal(15)*p+Decimal(6)*p*p)

def exponent_log_failure(p,h):
    # Decimal permits extremely small failures for arbitrary concatenation depth.
    q=Decimal(str(p))
    for _ in range(h): q=f_decimal(q)
    return q

def allocation(M,p,q,delta,s):
    """R04 exact integer pooling for M=power of 2, success at least 1-delta."""
    k=M.bit_length()-1
    assert 2**k==M and p>0 and q>0 and s>1
    cs=(s-1)**2/(2*s)
    K=[0]*(k+1)
    K[k]=math.ceil(math.log(2*M/delta)/cs)
    for j in range(k,0,-1): K[j-1]=math.ceil(s*K[j]/q)
    m=math.ceil(s*K[0]/p)
    return {'M':M,'s':s,'m':m,'K':K,'attempts':M*m}

def optimized_allocation(M,p,q,delta):
    options=[allocation(M,p,q,delta,s/100) for s in range(105,251)]
    return min(options,key=lambda a:a['attempts'])

def certified_success_lower(M,m,p,q,K):
    # Numerical Chernoff/union certificate, used only for numeric inspection.
    s=1 # no additional assumptions
    terms=[]
    mu0=m*p
    if mu0<K[0]: raise ArithmeticError('insufficient elementary trials')
    terms.extend([math.exp(-(mu0-K[0])**2/(2*mu0))]*M)
    for j in range(1,len(K)):
        muj=K[j-1]*q
        if muj<K[j]: raise ArithmeticError('insufficient swap trials')
        terms.extend([math.exp(-(muj-K[j])**2/(2*muj))]*(M//(2**j)))
    return max(0,1-sum(terms))

# symbolic exact algebra, including sharp 50% erasure threshold
x=sp.symbols('x',real=True)
fx=10*x**3-15*x**4+6*x**5
assert sp.factor(fx-x) == x*(x-1)*(2*x-1)*(3*x**2-3*x-1)
assert sp.simplify(fx.subs(x,sp.Rational(1,2))-sp.Rational(1,2))==0
assert sp.simplify(fx + fx.subs(x,1-x) - 1)==0
assert sp.simplify(sp.diff(fx,x)-30*x*x*(1-x)**2)==0
for p in np.linspace(0.0001,0.4999,300): assert f(float(p)) < float(p)
for p in np.linspace(0.5001,0.9999,300): assert f(float(p)) > float(p)

# R09 physicalized single optical stage, 1550 nm and bounded bypass quadrature
c=299792458.0
wave=1550e-9
omega_opt=2*math.pi*c/wave
Omega_max=2*math.pi*9.817477042468102e6
t_min=math.pi/(2*Omega_max)
T_r09=40e-9
gamma_rail=1e4
rail_r09=math.exp(-gamma_rail*T_r09)
rail_best=math.exp(-gamma_rail*t_min)
rail_target_1e8=-math.log1p(-1e-8)/t_min
q_required=omega_opt/rail_target_1e8
assert t_min<=T_r09
assert abs(rail_r09-0.9996000799893344)<1e-14

# synthetic single photon (not destructive detector): conversion 95%, memory capture 90%, R09 rail stage
eta_conversion=.95
eta_capture=.90
eta_component=eta_conversion*eta_capture*rail_r09
fiber_alpha_db_km=.2
threshold_km=10/fiber_alpha_db_km*math.log10(2*eta_component)

def eta_total(length_km):
    return 10**(-fiber_alpha_db_km*length_km/10)*eta_component

rows=[]
for length in (2,5,8,10,12,25):
    eta=eta_total(length); p0=1-eta
    r={'span_km':length,'eta_fiber_component':eta,'p_erasure_0':p0,'regime':'correctable' if p0<.5 else 'nonconvergent'}
    for h in range(9):
        r[f'p_erasure_h{h}']=float(exponent_log_failure(p0,h))
    rows.append(r)

# each entry is a finite network; 5 km conservative per-segment length
# for 1000, 10000, 1000000 km choose power-of-2 segments >= length/5 km
lengths=(200,1000,10000,1000000)
network=[]
for L in lengths:
    M=2**math.ceil(math.log2(L/5))
    h=5
    p_phys_erasure=1-eta_total(5)
    p_encoded_erasure=exponent_log_failure(p_phys_erasure,h)
    p_encoded=1-float(p_encoded_erasure)
    # Conservative p=0.99 prevents float rounding of p_encoded near unity.
    assert p_encoded_erasure < Decimal('.01')
    p_design=0.99
    opt=optimized_allocation(M,p_design,.5,1e-6)
    P_phases=math.ceil(M*3*(.03**2)/(-2*math.log1p(-2*1e-6)))
    # loss per logical code block (erasure only)
    union_bound=Decimal(opt['attempts'])*p_encoded_erasure
    N_modes=opt['attempts']*5**h
    condition_lower=certified_success_lower(M,opt['m'],p_design,.5,opt['K'])
    network.append({
      'L_km':L,'M_segments':M,'max_span_km':L/M,
      'code_depth':h,'photons_per_logical':5**h,
      'logical_erasure_per_attempt':str(p_encoded_erasure),
      'pooled_parallel_accepted_per_span':opt['m'],'s_pool':opt['s'],'design_lower_bound_p_link':p_design,
      'logical_link_attempts_total':opt['attempts'],
      'physical_photon_channel_uses':N_modes,
      'union_erasure_budget_if_every_block_required':str(union_bound),
      'phase_pilot_triples_per_span_for_F_ge_0p999999':P_phases,
      'bell_swap_success_probability':.5,
      'pooled_success_lower_bound':condition_lower
    })

# Resource audit: in a fully heralded erasure-only link, coding is not automatically economical.
M_a=2048
raw_opt=optimized_allocation(M_a,eta_total(5),.5,1e-6)
coded_opt=next(y for y in network if y['L_km']==10000)
result_placeholder={'raw_elementary_success':eta_total(5),
 'raw_optical_photon_uses':raw_opt['attempts'],
 'raw_m_per_span':raw_opt['m'],
 'coded_photon_uses':coded_opt['physical_photon_channel_uses'],
 'coded_over_raw_ratio':coded_opt['physical_photon_channel_uses']/raw_opt['attempts']}

# one-shot every finite segment can be protected with 5**h physical carriers; event bound ≤ M e_h
fixed=10_000
M_fixed=math.ceil(fixed/5)
e0=1-eta_total(5)
per_link=[]
for h in range(7):
    eh=exponent_log_failure(e0,h)
    per_link.append({'depth':h,'photons_per_encoded_link':5**h,'logical_erasure':str(eh),
                     '2000_link_union_bound':str(min(Decimal(1),Decimal(M_fixed)*eh)),
                     '2000_link_photon_uses':M_fixed*5**h})

result={
 'type':'synthetic mathematical protocol, not measured, not certified hardware',
 'source_version':'R09',
 'stage':{'T_R09_s':T_r09,'gamma_rail_inv_s':gamma_rail,'rail_survival_R09':rail_r09,
          'Omega_max_rad_s':Omega_max,'CD_speed_limit_T_min_s':t_min,
          'rail_survival_at_amplitude_speed_limit':rail_best,
          'rail_loss_rate_to_reach_1e_minus8_at_T_min_inv_s':rail_target_1e8,
          'quality_factor_needed_1550nm_for_1e_minus8':q_required},
 'interface':{'conversion':eta_conversion,'capture':eta_capture,'local_CD_survival':rail_r09,
              'net_component':eta_component,'fiber_alpha_db_per_km':fiber_alpha_db_km,
              'critical_span_km_for_5_qubit_erasure_concatenation':threshold_km},
 'span_cases':rows,
 'network':network,
 'herald_only_comparison_10000km':result_placeholder,
 'one_shot_encoded':per_link,
 'calculus':{'erasure_failure_polynomial':'10p^3-15p^4+6p^5',
             'f(p)-p_factor':'p(p-1)(2p-1)(3p^2-3p-1)',
             'threshold':'exactly 1/2 for concatenated five-qubit erasure gadget with perfect gates'},
 'limitations':['all gates and encoder/decoder ideal','perfect erasure flag',
                'independent physical erasures','Gaussian pilot unwrapped and independent',
                'independent heralded swaps with declared q','no measurement back action beyond model',
                'not a verified physical network','no unconditional 100 percent or arbitrary-noise immunity']
}
with (DATA/'r10_results.json').open('w') as fh:json.dump(result,fh,indent=2)
with (DATA/'r10_span.csv').open('w',newline='') as fh:
 w=csv.DictWriter(fh,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
with (DATA/'r10_network.csv').open('w',newline='') as fh:
 w=csv.DictWriter(fh,fieldnames=network[0].keys());w.writeheader();w.writerows(network)
with (DATA/'r10_erasure_depth.csv').open('w',newline='') as fh:
 w=csv.DictWriter(fh,fieldnames=per_link[0].keys());w.writeheader();w.writerows(per_link)

# plots: physical local loss, threshold, and erasure recursion (no custom color specification)
fig,ax=plt.subplots(figsize=(7.8,4.5))
for L in (2,5,8,10,12,25):
 p0=1-eta_total(L)
 vals=[float(exponent_log_failure(p0,h)) for h in range(8)]
 ax.semilogy(range(len(vals)),[max(v,1e-100) for v in vals],'.-',label=f'{L} km')
ax.set_xlabel('Concatenation depth h ([[5,1,3]] erasure code)')
ax.set_ylabel('Logical erasure probability')
ax.set_title('Exact five-qubit erasure recursion: sharp p = 1/2 boundary')
ax.set_ylim(1e-65,1.2);ax.grid(True,alpha=.25);ax.legend(ncol=3)
fig.tight_layout(); fig.savefig(FIG/'r10_erasure_threshold.png',dpi=190);fig.savefig(FIG/'r10_erasure_threshold.pdf');plt.close(fig)

fig,ax=plt.subplots(figsize=(8.4,4.6))
t_ns=np.linspace(0,60,300)
ax.plot(t_ns,100*np.exp(-gamma_rail*t_ns*1e-9),label='Physical rail survival (gamma = 10^4 /s)')
ax.axvline(t_min*1e9,ls='--',label=f'bounded-CD minimum {t_min*1e9:.3f} ns')
ax.axvline(T_r09*1e9,ls=':',label='R09 40 ns schedule')
ax.scatter([t_min*1e9,T_r09*1e9],[100*rail_best,100*rail_r09],zorder=4)
ax.set_xlabel('Optical dark-state transfer duration (ns)')
ax.set_ylabel('Ideal survival probability (%)')
ax.set_title('Finite-strength control + positive rail loss cannot attain exact 100%')
ax.grid(True,alpha=.25);ax.legend(loc='lower left',fontsize=8)
fig.tight_layout();fig.savefig(FIG/'r10_time_loss_bound.png',dpi=190);fig.savefig(FIG/'r10_time_loss_bound.pdf');plt.close(fig)

# finite probability no-go visual, with sample p=.8 unit-transmissivity independent tries
fig,ax=plt.subplots(figsize=(7.8,4.5))
num=np.arange(1,121)
for p_single in (.2,.5,.8):
 ax.semilogy(num,np.maximum((1-p_single)**num,1e-100),label=f'elementary herald p={p_single}')
ax.set_xlabel('Number of independent elementary attempts')
ax.set_ylabel('Probability of no herald at all')
ax.set_title('Finite redundancy: arbitrarily small failure, never exact zero')
ax.grid(True,alpha=.25);ax.legend()
fig.tight_layout();fig.savefig(FIG/'r10_finite_redundancy.png',dpi=190);fig.savefig(FIG/'r10_finite_redundancy.pdf');plt.close(fig)

# robust deterministic assertions
assert 0<rail_best<1 and rail_best>rail_r09
assert eta_total(5)>.5 and eta_total(12)<.5
assert 11 < threshold_km <12
assert Decimal(per_link[5]['logical_erasure'])>0
assert Decimal(per_link[5]['2000_link_union_bound'])<Decimal('1e-6')
for z in network:
 assert z['M_segments'] >= z['L_km']/5
 assert z['pooled_success_lower_bound']>=.999998999999
 assert Decimal(z['logical_erasure_per_attempt']) >0
 assert z['phase_pilot_triples_per_span_for_F_ge_0p999999']>0

print('R10 exact-symbolic, recurrence and synthetic pooling tests: PASS')
print('herald-only comparison 10000 km',result_placeholder)
print('positive endpoint rail loss ceiling',rail_r09,'speed-limit rail ceiling',rail_best)
print('critical segment length',threshold_km)
for a in per_link:print('code',a)
for a in network:print('network',a)
