#!/usr/bin/env python3
"""R16 verified two-sided [[5,1,3]] Bell-resource preparation.

Entire input state, error model, 5-qubit code, exact Pauli/syndrome calculations
and 1-flag parity-gadget fault enumeration are explicitly specified.
Not a physical trapped-ion device certification. Author: Mr.K.
"""
from __future__ import annotations
import csv, itertools, json, math
from collections import Counter
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
STAB=('XZZXI','IXZZX','XIXZZ','ZXIXZ')
PAULI={'I':(0,0),'X':(1,0),'Y':(1,1),'Z':(0,1)}
STATES='IXYZ'


def syndrome(seq):
    return tuple(sum((PAULI[p][0]*PAULI[g][1]+PAULI[p][1]*PAULI[g][0]) for p,g in zip(seq,gen))%2 for gen in STAB)


def xor_words(a,b):
    return ''.join(next(q for q,bits in PAULI.items() if bits==(PAULI[x][0]^PAULI[y][0],PAULI[x][1]^PAULI[y][1])) for x,y in zip(a,b))


def logical_class(seq):
    return (sum(PAULI[p][1] for p in seq)%2,sum(PAULI[p][0] for p in seq)%2)


def bitidx(t):
    return sum(b<<(len(t)-i-1) for i,b in enumerate(t))

REP=['IIIII']*16
for i in range(5):
    for p in 'XYZ':
        w=['I']*5;w[i]=p;w=''.join(w)
        idx=bitidx(syndrome(w));assert idx and REP[idx]=='IIIII'
        REP[idx]=w
assert len(set(REP))==16

MAT={'I':np.eye(2,dtype=complex), 'X':np.array([[0,1],[1,0]],complex),
     'Y':np.array([[0,-1j],[1j,0]],complex), 'Z':np.diag([1,-1]).astype(complex)}

def tens(seq):
    q=np.array([[1]],dtype=complex)
    for c in seq:q=np.kron(q,MAT[c])
    return q

S=[tens(s) for s in STAB]
I32=np.eye(32,dtype=complex)
Q=[]
for k in range(16):
    proj=I32.copy()
    for i,g in enumerate(S):proj=proj@(I32+(-1)**((k>>(3-i))&1)*g)/2
    assert abs(np.trace(proj)-2)<1e-10
    assert np.linalg.norm(proj@proj-proj)<1e-10
    assert np.linalg.norm(proj-proj.T)<1e-10
    Q.append(proj)
assert np.linalg.norm(sum(Q)-I32)<1e-10
R=[tens(r) for r in REP]
TARGET=Q[0]/math.sqrt(2)
assert abs(np.vdot(TARGET,TARGET)-1)<1e-11

# For input error M acting on node B, the unnormalized amplitude matrix is
# Q_s M^T Q_t^T /sqrt(32); after syndrome correction Ehat and parallel
# co-frame Rs on A, Rs* on B, the output is Rs Q_s M^T Q_t^T
# Ehat^T Rs^dagger up to scalar. It must lie on the TARGET line for
# no error or any one-pair arbitrary linear error M.
def corrected_matrix(M,s,t):
    e=s^t; Ehat=R[e]
    return R[s]@Q[s]@M.T@Q[t].T@(R[s].conj()@Ehat).T

def target_overlap(V):
    n2=float(np.vdot(V,V).real)
    if n2<1e-22:return None
    return float(abs(np.vdot(TARGET,V))**2/n2)

exact_tests=0
for err in ['IIIII']+REP[1:]:
    M=tens(err);e=bitidx(syndrome(err))
    for s in range(16):
        t=s^e
        V=corrected_matrix(M,s,t)
        assert abs(target_overlap(V)-1)<1e-10,(err,s,t,target_overlap(V))
        exact_tests+=1

# Non-Pauli and coherent local single-qubit Kraus operators; project onto
# all possible A and B syndrome outcomes. State is rank-one TARGET on
# every branch with nonzero probability, despite noisy input.
rng=np.random.default_rng(161012)
nonpauli_checks=0
for site in range(5):
    for _ in range(5):
        local=rng.normal(size=(2,2))+1j*rng.normal(size=(2,2))
        local/=np.linalg.norm(local)
        full=np.eye(1,dtype=complex)
        for j in range(5):full=np.kron(full,local if j==site else MAT['I'])
        # Because a single-site arbitrary K expands on I, X, Y, Z,
        # only 4 different relative syndromes can occur.
        for s in range(16):
            for e in (0,*[bitidx(syndrome(''.join((p if j==site else 'I') for j in range(5)))) for p in 'XYZ']):
                V=corrected_matrix(full,s,s^e)
                fid=target_overlap(V)
                if fid is not None:
                    assert abs(fid-1)<1e-10,(site,s,e,fid)
                    nonpauli_checks+=1
assert nonpauli_checks==5*5*16*4

# Logical Pauli error from arbitrary five-pair Pauli corruption. Output
# class is Ehat E, independent of the common random syndrome s.
weight_counts={k:[0]*4 for k in range(6)}
for error in itertools.product(STATES,repeat=5):
    error=''.join(error)
    corrected=xor_words(error,REP[bitidx(syndrome(error))])
    cl=logical_class(corrected)
    k=sum(c!='I' for c in error)
    weight_counts[k][2*cl[0]+cl[1]]+=1
assert weight_counts=={0:[1,0,0,0],1:[15,0,0,0],2:[0,30,30,30],
                       3:[60,70,70,70],4:[135,90,90,90],5:[45,66,66,66]}


def f(p):
    return (10*p*p*(1-p)**3+(70/9)*p**3*(1-p)**2+
            (10/3)*p**4*(1-p)+(22/27)*p**5)

def combination_error(*probs):
    return .75*(1-math.prod(1-(4*p/3) for p in probs))

# Exact Clifford propagation of Pauli fault through a weight-four check
# of the form P1 P2 P3 P4. a=0, flag=1, data=2,3,4,5.
def gate_ops(gen):
    targets=[i for i,p in enumerate(gen) if p!='I']
    assert len(targets)==4 and set(gen)<={'I','X','Z'}
    op=lambda i:('CX' if gen[targets[i]]=='X' else 'CZ',0,i+2)
    return [op(0),('CX',0,1),op(1),op(2),('CX',0,1),op(3)]

def conj(pauli,gate):
    xx=list(pauli[0]);zz=list(pauli[1]);name,c,t=gate
    if name=='CX':xx[t]^=xx[c];zz[c]^=zz[t]
    elif name=='CZ':zz[t]^=xx[c];zz[c]^=xx[t]
    else:raise ValueError(gate)
    return tuple(xx),tuple(zz)

def dataword(P):
    xx,zz=P
    return ''.join(next(q for q, val in PAULI.items() if val==(xx[k],zz[k])) for k in range(2,6))

census=Counter();records=[]
for block in 'AB':
    for gi,full_gen in enumerate(STAB):
        gen=''.join(x for x in full_gen if x!='I')
        assert len(gen)==4
        gates=gate_ops(full_gen)
        for loc,(name,u,v) in enumerate(gates):
            for p,q in itertools.product(STATES,repeat=2):
                if p=='I' and q=='I':continue
                x=[0]*6;z=[0]*6
                x[u],z[u]=PAULI[p];x[v],z[v]=PAULI[q]
                state=tuple(x),tuple(z)
                for gate in gates[loc+1:]:state=conj(state,gate)
                flagged=int(state[0][1])
                word=dataword(state)
                corrected=xor_words(word,gen)
                weight=min(sum(c!='I' for c in word),sum(c!='I' for c in corrected))
                # If unflagged then physical data fault is (up to measured
                # stabilizer) no worse than one Pauli error.
                assert flagged or weight<=1,(block,gi,loc,p,q,word)
                census[('flagged' if flagged else 'unflagged',weight)]+=1
                records.append({'block':block,'stabilizer':gi+1,'gate_index':loc+1,'gate':name,
                                'Pauli_on_gate_1':p,'Pauli_on_gate_2':q,
                                'flag_Z_bit':flagged,'syndrome_X_flip':state[1][0],
                                'data_pauli':word,'weight_mod_stabilizer':weight})
assert len(records)==8*6*15==720
assert census=={('unflagged',0):112,('unflagged',1):352,
                ('flagged',0):64,('flagged',1):96,('flagged',2):96},census

# Witness for the danger of an unflagged naive four-control extraction:
# an X fault on syndrome ancilla after control-P2 propagates as P3 P4.
# For S1=X1 Z2 Z3 X4 this creates I I Z X I, which single-pair
# decoding misreads as an error on qubit 5 and leaves a nontrivial logical.
hook='IIZXI'
uh=REP[bitidx(syndrome(hook))]
res=xor_words(hook,uh)
assert uh=='IIIIZ' and res=='IIZXZ' and logical_class(res)!=(0,0)

p=.01;q=.001
p_encoded=f(p);q_analyzer=f(q)
end2=combination_error(p_encoded,p_encoded,q_analyzer)
rows=[]
for p0 in [1e-4,1e-3,1e-2,.05,.10,.1375,.14]:
    h=p0
    for k in range(5):
        rows.append({'initial_physical_Bell_error':p0,'concatenation_level':k,
                     'physical_pair_resources':5**k,'logical_Bell_error':h})
        h=f(h)

network_rows=[]
for n in (8,40,400,40000):
    p_h=.01;q_h=.001;h=0
    while n*p_h+(n-1)*q_h>1e-3:
        p_h,q_h=f(p_h),f(q_h)
        h+=1
        assert h<10
    row={'segments':n,'distance_km':25*n,'level':h,'physical_bell_pairs_per_encoded_resource':5**h,
         'logical_link_error':p_h,'logical_readout_error':q_h,
         'union_network_error_bound':n*p_h+(n-1)*q_h}
    assert row['union_network_error_bound']<=.001
    network_rows.append(row)
with (ROOT/'data'/'R16_NETWORK_BUDGET.csv').open('w',newline='') as file:
    writer=csv.DictWriter(file,fieldnames=list(network_rows[0]));writer.writeheader();writer.writerows(network_rows)
assert [row['level'] for row in network_rows]==[2,2,3,3]

results={'new_mathematical_results':{
    'deterministic_5_to_1_Bell_creation':'ideal 8-syndrome extraction, conditional paired Pauli frames',
    'any_single_pair_CPTP':'exactly corrected for any local CPTP map supported on one Bell pair',
    'syndrome_outcome_distribution':'16 common outcomes each probability 1/16 for 5 ideal EPR pairs',
    'dense_Pauli_cases_passed':exact_tests,
    'dense_non_Pauli_local_Kraus_branches_passed':nonpauli_checks,
    'five_pair_pattern_enumeration':1024,
    'weight_counts':weight_counts,
    'exact_readout_and_preparation_polynomial':'f(p)=10p^2(1-p)^3+(70/9)p^3(1-p)^2+(10/3)p^4(1-p)+(22/27)p^5',
    'one_flag_gate_census':{'all_clifford_two_qubit_pauli_faults':len(records),
      'unflagged_mod_stabilizer_weight_0':census[('unflagged',0)],
      'unflagged_mod_stabilizer_weight_1':census[('unflagged',1)],
      'flagged_mod_stabilizer_weight_0':census[('flagged',0)],
      'flagged_mod_stabilizer_weight_1':census[('flagged',1)],
      'flagged_mod_stabilizer_weight_2':census[('flagged',2)]},
    'unflagged_hook_witness':{'data_pauli':hook,'decoding_guess':uh,'residual_logical':res},
    'general_input_state_certification':'F(output,target)>=F(input,5-EPR), ideal CPTP recovery',
    'full_circuit_certificate':'F>=1-input_infidelity-Diamond_total/2, requires verified full quantum instrument'},
  'synthetic_example':{'physical_Bell_symbol_error_p':p,'physical_readout_symbol_error_q':q,
                        'encoded_resource_error_f_p':p_encoded,'logical_analyzer_error_f_q':q_analyzer,
                        'two_resource_one_analyzer_error':end2,
                        'two_resource_one_analyzer_fidelity':1-end2,'network_budget_table':network_rows},
  'limitations':'single-gadget error propagation is not a globally fault-tolerant noisy encoder; no hardware measured CPTP errors; flagged paths need further decoding; arbitrary-noise perfect fidelity is impossible.'}
(ROOT/'data'/'R16_RESULTS.json').write_text(json.dumps(results,indent=2,sort_keys=True)+'\n')
with (ROOT/'data'/'R16_FLAG_FAULT_CENSUS.csv').open('w',newline='') as file:
    writer=csv.DictWriter(file,fieldnames=list(records[0]));writer.writeheader();writer.writerows(records)
with (ROOT/'data'/'R16_RESOURCE_RECURSION.csv').open('w',newline='') as file:
    writer=csv.DictWriter(file,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
print('PASS R16: 256 Pauli dense matrix checks,',nonpauli_checks,'non-Pauli branches, 1024 Pauli patterns, 720 flag-gadget faults')
print('R16 flag fault census:',dict(census))
print('one-pair fault example:',hook,'decode=',uh,'residual=',res)
print('synthetic 2 resources+readout: error=',end2,'fidelity=',1-end2)
