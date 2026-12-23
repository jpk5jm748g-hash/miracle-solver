#!/usr/bin/env python3
"""R18 explicit 2-round noisy-flag verifier and destructive logical Bell test.

Scope: perfect initial five Bell pairs; one arbitrary local Pauli fault at one
listed primitive location, otherwise ideal native Clifford gates/readouts.
Rejected verification trajectories are not successes; accepted single-fault
trajectories must return the correct logical Bell measurement bits. All
counting is combinatorial, no laboratory calibration is imported.
Author: Mr.K.
"""
from __future__ import annotations
import csv, json, math, sys
from pathlib import Path
from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction

ROOT=Path(__file__).resolve().parents[1]; SRC=ROOT/'source'; DATA=ROOT/'data'
sys.path.insert(0,str(SRC))
import r17_flag_recovery as m
import r15_bell_transversal as bell

# 90 prep locations: 48 two-qubit, 32 ancilla-boundary, 10 input data;
# 80 locations per repeated flagged verifier; 20 transversal Bell analyzer.
prep=m.record + m.boundary
verifier=m.record + [b for b in m.boundary if b['check'] is not None]
assert len(prep)==846 and len(verifier)==816
PAULI_TO_BELL={'I':0,'X':2,'Z':1,'Y':3}

def normalized(e):
    if 'word' in e:return e
    raise AssertionError('not an R17 tuple')

def true_syn(e):return tuple(e['syndrome'])

def firstpass(e):
    i=e['check'];s=true_syn(e);z=e['check_ancilla_bitflip']
    assert i is not None
    return tuple(0 if k<i else (z if k==i else s[k]) for k in range(4))

def correctable(e):
    s=true_syn(e)
    return m.xor(e['word'],m.REP[s]) in m.stab_group

def logical_bell_output(word):
    symbols=[PAULI_TO_BELL[q] for q in word]
    return tuple(bell.decode_flips(symbols))

# STAGE A: if the sole location fault is in the original preparation, BOTH
# following verifier rounds are fault-free. Their true syndrome equals the
# final post-preparation syndrome. R17 lookup therefore restores the Bell
# resource exactly, including flagged branches.
prep_counts=Counter()
for e in prep:
    s=true_syn(e)
    if e['flag']:
        correction=m.lookup[(e['node'],e['check'],1,s)]
        prep_counts['flagged']+=1
    else:
        correction=m.REP[s]
        prep_counts['unflagged']+=1
    assert m.xor(e['word'],correction) in m.stab_group
    assert logical_bell_output(m.xor(e['word'],correction))==(0,0)
    prep_counts['accepted_exact']+=1
assert prep_counts['accepted_exact']==846


# STAGE B: if a sole fault hits round V1, the later V2 is exact. Abort if
# a verifier flag fires, or if the first syndrome record is inconsistent
# with the second. On any accepted branch, V2 is the true final syndrome
# and standard unflagged recovery is sufficient.
v1_counts=Counter();v1_witness=[];v1_accept_by_loc={}
for e in verifier:
    key=(e['node'],e['check'], e['gate'] if 'gate' in e else e['kind'])
    v1_accept_by_loc.setdefault(key,[0,0])[1]+=1
    if e['flag']:
        v1_counts['rejected_flag']+=1
        continue
    if firstpass(e)!=true_syn(e):
        v1_counts['rejected_mismatch']+=1
        continue
    assert correctable(e)
    assert logical_bell_output(m.xor(e['word'],m.REP[true_syn(e)]))==(0,0)
    v1_counts['accepted_exact']+=1
    v1_accept_by_loc[key][0]+=1
assert sum(v1_counts.values())==816

# STAGE C: if the sole fault hits *last* verification round V2, V1 gives
# the true clean syndrome. In accepted branches, a flag did not fire, so
# the terminal data Pauli is single-site-correctable modulo its stabilizer,
# even if the record has not yet caught the actual terminal data error.
# We pass the block directly to R15's transverse destructive Bell analyzer.
v2_counts=Counter();v2_witness=[];v2_accept_by_loc={}
for e in verifier:
    key=(e['node'],e['check'], e['gate'] if 'gate' in e else e['kind'])
    v2_accept_by_loc.setdefault(key,[0,0])[1]+=1
    if e['flag']:
        v2_counts['rejected_flag']+=1;continue
    if firstpass(e)!=(0,0,0,0):
        v2_counts['rejected_mismatch']+=1;continue
    assert correctable(e)
    assert logical_bell_output(e['word'])==(0,0),(e,logical_bell_output(e['word']))
    v2_counts['accepted_correctable_by_bell_analyzer']+=1
    v2_accept_by_loc[key][0]+=1
    if true_syn(e)!=(0,0,0,0):
        v2_counts['accepted_but_raw_bell_not_exact']+=1
        if not v2_witness:
            v2_witness.append(dict(node=e['node'],check=e['check']+1,
                 word=e['word'],observed=''.join(map(str,firstpass(e))),
                 true_terminal_syndrome=''.join(map(str,true_syn(e))),
                 kind=e.get('kind','two_qubit_gate'),
                 logical_readout=list(logical_bell_output(e['word']))))
assert v2_counts['accepted_but_raw_bell_not_exact']>0
assert v2_counts['accepted_correctable_by_bell_analyzer']+v2_counts['rejected_flag']+v2_counts['rejected_mismatch']==816

# STAGE D: 20 physical locations in five disjoint Bell analyzer pairs.
# A single one- or two-qubit Pauli fault in one pair changes at most one
# of the five 2-bit physical Bell symbols; perfect R15 classical syndrome
# processing corrects every such 1-pair symbol error.
analyzer_counts=Counter()
for i in range(5):
    for pa in 'IXYZ':
        for pb in 'IXYZ':
            if pa==pb=='I':continue
            # Insert two-qubit Pauli AFTER the physical CNOT and BEFORE H_A.
            # Subsequent H_A swaps X and Z. The Z measurements then flip
            # for (Z_A or Y_A), respectively (X_B or Y_B).
            physical_symbol=int(pa in 'ZY')+2*int(pb in 'XY')
            z=[0]*5;z[i]=physical_symbol
            assert bell.decode_flips(z)==(0,0)
            analyzer_counts['CNOT_Pauli_labels']+=1
    for p in 'XYZ':
        z=[0]*5;z[i]=int(p in 'XY')
        assert bell.decode_flips(z)==(0,0)
        analyzer_counts['Hadamard_Pauli_labels']+=1
    for readout in (0,1):
        z=[0]*5;z[i]=1<<readout
        assert bell.decode_flips(z)==(0,0)
        analyzer_counts['readout_bit_flip_labels']+=1
assert analyzer_counts['CNOT_Pauli_labels']==75
assert analyzer_counts['Hadamard_Pauli_labels']==15
assert analyzer_counts['readout_bit_flip_labels']==10
assert len(v1_accept_by_loc)==len(v2_accept_by_loc)==80
assert all(num in (3,15) for _,num in v1_accept_by_loc.values())
assert all(num in (3,15) for _,num in v2_accept_by_loc.values())
weighted_first_verifier=sum((Fraction(ok,total) for ok,total in v1_accept_by_loc.values()),Fraction(0,1))
weighted_second_verifier=sum((Fraction(ok,total) for ok,total in v2_accept_by_loc.values()),Fraction(0,1))
weighted_one_fault_accepted_locations=Fraction(110,1)+weighted_first_verifier+weighted_second_verifier
assert weighted_one_fault_accepted_locations==Fraction(440,3)
assert 110<=weighted_one_fault_accepted_locations<=270
LOC=90+80+80+20
LAB=846+816+816+100
assert LOC==270 and LAB==2578
assert sum(v1_counts.values())==816

def loss_bound(r):
    with localcontext() as c:
        c.prec=70
        p=Decimal(str(r));K=LOC
        p0=(1-p)**K
        p1=Decimal(K)*p*(1-p)**(K-1)
        p2=Decimal(1)-p0-p1
        # The ideal no-fault run is always accepted; all accepted outcomes
        # with at most one fault have correct logical Bell readout.
        pacc_lower=p0+(Decimal(weighted_one_fault_accepted_locations.numerator)/Decimal(weighted_one_fault_accepted_locations.denominator))*p*(1-p)**(K-1)
        fail_cond_upper=min(Decimal(1),max(Decimal(0),p2/pacc_lower))
        return dict(local_fault_rate=float(p),locations=K,
              fault_free_acceptance_probability=float(p0),
              fault_free_or_accepted_one_fault_success_lower=float(pacc_lower),
              at_least_two_fault_probability=float(p2),
              pair_union_upper=float(Decimal(K*(K-1)//2)*p*p),
              accepted_logical_error_probability_upper=float(p2),
              conditional_logical_error_upper=float(fail_cond_upper),
              conditional_logical_correctness_floor=float(1-fail_cond_upper),
              no_postselection_raw_bell_fidelity_certified=False)

sens=[loss_bound(x) for x in (1e-6,1e-5,2e-5,1e-4,2e-4,1e-3)]
assert sens[3]['conditional_logical_correctness_floor']>0.999
# For arbitrary local-stochastic correlated fault location indicators,
# P(S subset of faulty) <= r^|S| implies P>=2 <= comb(K,2)*r^2,
# P(accept) >= 1-K*r, for K*r<1. Thus the following explicit bound.
network=[]
for N in (8,40,400,40000):
    eps=1e-3
    # split slack into pair-union event, and ensure K*r<=1/2
    r=math.sqrt(eps/(2*N*math.comb(LOC,2)))
    assert LOC*r <.5
    per_factory_cond_upper=math.comb(LOC,2)*r*r/(1-LOC*r)
    assert N*per_factory_cond_upper<=eps*(1+1e-10)
    network.append(dict(links=N, distance_km=25*N,
        sufficient_local_stochastic_r=r,
        conditional_accepted_logical_error_upper_per_factory=per_factory_cond_upper,
        total_union_error_budget=N*per_factory_cond_upper,
        worst_case_local_acceptance_floor=max(0,1-LOC*r)))

with (DATA/'R18_VERIFIER_FAULT_CENSUS.csv').open('w',newline='') as f:
    rec=[]
    for label,c in [('PREP',prep_counts),('VERIFY_1',v1_counts),('VERIFY_2',v2_counts),('ANALYZER',analyzer_counts)]:
        for name,count in c.items():rec.append(dict(stage=label,classification=name,count=count))
    w=csv.DictWriter(f,fieldnames=['stage','classification','count']);w.writeheader();w.writerows(rec)
for filename,rows in [('R18_LOGICAL_ERROR_CERTIFICATE.csv',sens),('R18_NETWORK_TARGETS.csv',network)]:
    with (DATA/filename).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
result=dict(version='R18',author='Mr.K',physical_assumptions='five perfect physical Bell pairs, fault-free environment outside 270 listed locations, ideal Clifford operations at nonfaulty sites; no erasure/loss during the circuit',
  protocol='8 flagged preparation checks + 8 first flagged syndrome checks + 8 second flagged syndrome checks, reject any verifier flag/mismatched verifier registers, R17 recovery + R15 transversal destructive logical Bell analysis',
  counts={'preparation_locations':90,'one_verifier_locations':80,
      'bell_analyzer_locations':20,'total_locations':LOC,
      'one_fault_pauli_cases_total':LAB,
      'preparation_faults':prep_counts['accepted_exact'],
      'verifier_1_faults':sum(v1_counts.values()),
      'verifier_2_faults':v2_counts['accepted_correctable_by_bell_analyzer']+v2_counts['rejected_flag']+v2_counts['rejected_mismatch'],
      'analyzer_fault_labels':sum(analyzer_counts.values()),
      'weighted_one_fault_accepted_sites_uniform_Pauli':float(weighted_one_fault_accepted_locations),
      'weighted_first_verifier_accepted_sites':str(weighted_first_verifier),
      'weighted_second_verifier_accepted_sites':str(weighted_second_verifier)},
  prep=dict(prep_counts),verifier_1=dict(v1_counts),verifier_2=dict(v2_counts),
  analyzer=dict(analyzer_counts),
  no_oracle_single_fault_guarantee='Every accepted trajectory with at most one declared physical Pauli location fault produces the correct R15 two-bit logical Bell outcome, even if the raw Bell state is not exact before measurement',
  raw_bell_failure_witness=v2_witness,independent_synthetic=sens,
  network_localstochastic_design=network,
  limitations=['Network conditional-error union estimates require independent accepted factories across links; without this, use the unconditional pair-event bound and a separate lower bound on global acceptance probability', 'The output Bell analyzer is destructive, this is not an accepted exact-pure-encoded-state preparation theorem','At least two physical faults may cause logical failure', 'Faults on an incoming ion-photon interface, losses, leakage, correlated nonlocal faults, and classical decode electronics are not certified', 'Physical code corrections after verification are ideal Pauli-frame tracking with no noisy feedforward circuit', 'This protocol trades heralded rejection for one-fault correctness. It does not assert 100 percent success probability'])
(DATA/'R18_RESULTS.json').write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n')
print('R18 PASS full composite census',json.dumps(result['counts'],indent=2))
print('R18 V1/V2',dict(v1_counts),dict(v2_counts))
print('R18 late-verifier witness',v2_witness)
print('R18 sample',sens[3])
print('R18 network',network)
