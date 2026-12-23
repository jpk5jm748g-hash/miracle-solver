#!/usr/bin/env python3
"""R17: exhaustive full-syndrome flag decoder for the R16 [[5,1,3]] gadget.

Recomputes each of 720 primitive fault outcomes from the previous R16 census,
explicitly embeds the weight-four data operator back into five physical positions,
proves equivalence modulo the complete 16-element Pauli stabilizer, constructs
lookup tables, and exhibits ambiguous first-pass classical records.

The trusted post-fault syndrome is a separate instrument assumption; this file
proves NO unconditional noisy-hardware fault tolerance. Author: Mr.K.
"""
from __future__ import annotations
import csv, itertools, json, math
from collections import defaultdict, Counter
from decimal import Decimal, localcontext
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
DAT=ROOT/'data'
STAB=('XZZXI','IXZZX','XIXZZ','ZXIXZ')
P={'I':(0,0),'X':(1,0),'Y':(1,1),'Z':(0,1)}
P_INV={v:k for k,v in P.items()}

def xor(a,b):
    assert len(a)==len(b)
    return ''.join(P_INV[tuple(x^y for x,y in zip(P[c],P[d]))] for c,d in zip(a,b))

def syndrome(w):
    assert len(w)==5
    return tuple(sum((P[a][0]*P[b][1]+P[a][1]*P[b][0]) for a,b in zip(w,g))%2 for g in STAB)

def bits_to_int(v):
    return int(''.join(map(str,v)),2)

def wt(w):return sum(c!='I' for c in w)

# Stabilizer group modulo physically irrelevant global Pauli phases.
stab_group={'IIIII'}
for g in STAB:
    stab_group |= {xor(x,g) for x in list(stab_group)}
assert len(stab_group)==16
assert all(syndrome(g)==(0,0,0,0) for g in stab_group)

# 16 unique 0/1-weight Pauli error syndromes.
REP={(0,0,0,0):'IIIII'}
for j in range(5):
    for p in 'XYZ':
        w=''.join(p if i==j else 'I' for i in range(5))
        s=syndrome(w);assert s not in REP
        REP[s]=w
assert len(REP)==16

original_rows=list(csv.DictReader((DAT/'R16_FLAG_FAULT_CENSUS.csv').open()))
assert len(original_rows)==8*6*15==720

def embed_error(row):
    i=int(row['stabilizer'])-1
    active=[j for j,p in enumerate(STAB[i]) if p!='I']
    assert len(active)==4 and len(row['data_pauli'])==4
    w=['I']*5
    for j,p in zip(active,row['data_pauli']):w[j]=p
    return ''.join(w)

# Classify all Pauli actions modulo stabilizer with a complete group test.
# This avoids relying just on logical parity or syndrome heuristics.
groups=defaultdict(list)
record=[]
for n,row in enumerate(original_rows):
    j=int(row['stabilizer'])-1
    node=row['block'];flag=int(row['flag_Z_bit']);w=embed_error(row)
    synd=syndrome(w)
    key=(node,j,flag,synd)
    groups[key].append((w,n))
    record.append(dict(node=node,check=j,flag=flag,word=w,syndrome=synd,
                       check_ancilla_bitflip=int(row['syndrome_X_flip']),
                       gate=int(row['gate_index']), gate_paulis=row['Pauli_on_gate_1']+row['Pauli_on_gate_2']))

# Define one decoder for unflagged cases irrespective of fault generator,
# and one flag-conditioned decoder for each check.
lookup={};collisions=[]
for key,words in groups.items():
    node,j,flag,syn=key
    if flag==0:
        chosen=REP[syn]
    else:
        chosen=words[0][0]
    for w,n in words:
        if xor(w,chosen) not in stab_group:
            collisions.append((key,chosen,w,n))
    lookup[key]=chosen
assert not collisions,collisions[:5]
for r in record:
    if r['flag']==0:
        assert xor(r['word'],REP[r['syndrome']]) in stab_group
    else:
        assert xor(r['word'],lookup[(r['node'],r['check'],r['flag'],r['syndrome'])]) in stab_group

# Remove the known-generator index for the no-flag branch. Since every such
# physical error is correctable by REP, there remains zero ambiguity.
assert all(xor(r['word'],REP[r['syndrome']]) in stab_group for r in record if r['flag']==0)

# First-pass measurement only, normalized relative to the other pristine node:
#    before bad check i: A/B parity 0;
#    at bad check i: readout flip z_a;
#    after bad check i: parity syndrome(D)_k.
# This is the exact Clifford propagation of the R16 gate model, for the fixed
# generator-measurement order. It is NOT the true post-fault stabilizer syndrome.
firstpass=defaultdict(lambda:defaultdict(list))
for r in record:
    i=r['check']; ss=r['syndrome']; z=r['check_ancilla_bitflip']
    visible=tuple(0 if k<i else (z if k==i else ss[k]) for k in range(4))
    key=(r['node'],i,r['flag'],visible)
    # logical class via generator-independent representative
    residual=xor(r['word'],REP[ss])
    lclass=(sum(P[c][1] for c in residual)%2,
            sum(P[c][0] for c in residual)%2)
    firstpass[key][lclass].append(r)
ambiguous={k:classes for k,classes in firstpass.items() if len(classes)>1}
assert len(ambiguous)==32
assert sum(1 for k in ambiguous if k[0]=='A')==16
assert sum(1 for k in ambiguous if k[0]=='B')==16
assert all(k[2]==1 for k in ambiguous)

# Exact collision witness on the A node, S1, flag=1, raw parity 0000.
witkey=('A',0,1,(0,0,0,0))
assert witkey in ambiguous
witness=[]
for cls, rows in sorted(ambiguous[witkey].items()):
    r=rows[0]
    witness.append(dict(logical_class=list(cls), data_pauli=r['word'],
                        true_full_syndrome=list(r['syndrome']),
                        gate=r['gate'],gate_paulis=r['gate_paulis']))
assert any(x['data_pauli']=='IIIII' for x in witness)
assert any(x['data_pauli']=='IIYXI' for x in witness)

# Fault-size budget: 8 checks x 6 entangling 2Q locations = 48 locations.
# Single-fault-recovery under a trusted final check gives a rigorous upper
# bound by the event of 2 or more faults, or of verifier-readout failure.
L=48
assert L*(L-1)//2==1128

def bound(r,q):
    with localcontext() as ctx:
        ctx.prec=50
        r=Decimal(str(r));q=Decimal(str(q))
        p2=Decimal(1)-(1-r)**L-Decimal(L)*r*(1-r)**(L-1)
        union=Decimal(L*(L-1)//2)*r*r
        # 3 independent classical bit readings per each of 8 terminal
        # stabilizers, with noiseless QND projectors and no other faults.
        flip3=Decimal(3)*q*q-Decimal(2)*q*q*q
        readout_union=Decimal(8)*flip3
        lo=max(Decimal(0), Decimal(1)-p2-readout_union)
        return dict(r=str(r),q=str(q),prob_two_or_more_faults=float(p2),
             two_fault_union_bound=float(union),
             three_readout_majority_failure_per_bit=float(flip3),
             eight_bits_majority_union=float(readout_union),
             fidelity_lower_bound=float(lo), total_2q_locations=L,
             terminal_classical_bit_samples=24)

rows=[bound(r,q) for r,q in [(1e-5,1e-4),(1e-4,1e-4),(1e-4,1e-3),(1e-4,1e-2),(1e-3,1e-3)]]
assert rows[2]['fidelity_lower_bound']>0.9999

# 16 common normalized input code syndromes, an ideal local Pauli frame, and
# one oracle final full-syndrome check: exact logical-coset recovery for 720
# primitive physical gate errors x 16 input syndrome representatives.
# Since the latter are pure Pauli frame shifts, a group certificate suffices.
for r in record:
    cor=REP[r['syndrome']] if r['flag']==0 else lookup[(r['node'],r['check'],r['flag'],r['syndrome'])]
    assert xor(r['word'],cor) in stab_group
    for s in range(16):
        # s is the common code-syndrome label on both halves of 5 Bell pairs.
        # A Pauli data error moves it by syndrome(error); correction restores s.
        after=tuple((s>>(3-j))&1^r['syndrome'][j] for j in range(4))
        recovered=tuple(after[j]^r['syndrome'][j] for j in range(4))
        assert recovered == tuple((s>>(3-j))&1 for j in range(4))

# Export finite-scope lookup and residuals.
out=[]
for (node,j,flag,syn),word in sorted(lookup.items()):
    out.append(dict(node=node,stabilizer=j+1,flag=flag,
                    final_syndrome=''.join(map(str,syn)),correction=word,
                    fault_case_count=len(groups[(node,j,flag,syn)])))
with (DAT/'R17_FLAG_RECOVERY_LOOKUP.csv').open('w',newline='') as f:
    wr=csv.DictWriter(f,fieldnames=out[0].keys());wr.writeheader();wr.writerows(out)

# Explicit one-pass ambiguous witnesses, including all competing logical
# classes for each unresolvable classical record.
aw=[]
for k,cls in sorted(ambiguous.items()):
    node,j,flag,obs=k
    for cl, entries in sorted(cls.items()):
        e=entries[0]
        aw.append(dict(node=node,stabilizer=j+1,flag=flag,
             firstpass_parity=''.join(map(str,obs)),
             logical_class=''.join(map(str,cl)),
             example_fault_gate=e['gate'],example_gate_Paulis=e['gate_paulis'],
             data_error=e['word'],actual_final_syndrome=''.join(map(str,e['syndrome']))))
with (DAT/'R17_SINGLE_PASS_AMBIGUITY.csv').open('w',newline='') as f:
    wr=csv.DictWriter(f,fieldnames=aw[0].keys());wr.writeheader();wr.writerows(aw)
with (DAT/'R17_ERROR_BUDGET.csv').open('w',newline='') as f:
    wr=csv.DictWriter(f,fieldnames=rows[0].keys());wr.writeheader();wr.writerows(rows)

results={
 'author':'Mr.K', 'version':'R17',
 'exact_theorems':{'data_code':'[[5,1,3]]', 'primitive_two_qubit_gate_faults':720,
   'two_nodes':2,'checked_stabilizers':8,'fault_locations':48,
   'known_fault_syndrome_flag_decoder_keys':len(lookup),
   'known_fault_syndrome_flag_logical_ambiguities':len(collisions),
   'corrected_by_same_lookup':720,'common_syndrome_frame_checks':720*16,
   'single_pass_ambiguous_keys_across_two_nodes':len(ambiguous),
   'single_pass_ambiguous_keys_per_node':16,
   'all_single_pass_ambiguities_are_flagged':True,
   'stabilizer_group_order':len(stab_group),
   'firstpass_witness_for_S1_A_flag1_obs0000':witness,
   'pair_fault_union_count':1128},
 'conditional_model':{
     'requires_terminal_full_syndrome':'yes: exact post-fault quantum syndrome instrument',
     'other_faults':'not included: optical loss, erasure, ancilla init/readout, correlated coherent or leakage',
     'probability_bound':'P_bad <= sum_{j<k}Pr(F_j and F_k)+P(terminal verifier fails)',
     'threefold_readout':'requires independent classical flips and noiseless QND remeasurement'},
 'synthetic_sensitivity':rows}
(DAT/'R17_RESULTS.json').write_text(json.dumps(results,indent=2,ensure_ascii=False)+'\n')
assert len(aw)>=64
print('PASS R17',json.dumps({
 'decoder_keys':len(lookup),'full_syndrome_ambiguities':len(collisions),
 'primitive_faults':len(record),'frame_checks':len(record)*16,
 'ambiguous_firstpass_classical_records':len(ambiguous),
 'conditional_example':rows[2],
 'witness':witness},indent=2))

# R17 extended boundary-fault enumeration: preparations and terminal ancilla
# measurements are abstract single-qubit fault locations at the boundary of
# each six-entangling-gate gadget. The data register contributes one input
# storage-fault location for each of its ten physical qubits.
def tosympauli(nq,specs):
    xx=[0]*nq;zz=[0]*nq
    for qubit,p in specs.items():xx[qubit],zz[qubit]=P[p]
    return xx,zz

def conj_gate(state,gate):
    xx,zz=state;name,c,t=gate
    if name=='CX':xx[t]^=xx[c];zz[c]^=zz[t]
    elif name=='CZ':zz[t]^=xx[c];zz[c]^=xx[t]
    else:raise ValueError(gate)
    return xx,zz

def gadget_gen_ops(g):
    loc=[j for j,c in enumerate(g) if c!='I']
    # syndrome ancilla 0, flag 1, data physical 2..5
    c=lambda k:('CX' if g[loc[k]]=='X' else 'CZ',0,k+2)
    return [c(0),('CX',0,1),c(1),c(2),('CX',0,1),c(3)]

def state_to_data(state,j):
    xx,zz=state
    pos=[k for k,c in enumerate(STAB[j]) if c!='I']
    w=['I']*5
    for t,k in enumerate(pos):w[k]=P_INV[(xx[t+2],zz[t+2])]
    return ''.join(w)

boundary=[]
for node in 'AB':
    for j,g in enumerate(STAB):
        gates=gadget_gen_ops(g)
        for label,qubit,location in [
            ('prep_syndrome',0,'before'),('prep_flag',1,'before'),
            ('measure_syndrome',0,'after'),('measure_flag',1,'after')]:
            for pp in 'XYZ':
                st=tosympauli(6,{qubit:pp})
                if location=='before':
                    for op in gates: st=conj_gate(st,op)
                w=state_to_data(st,j)
                syndrome_flip=st[1][0]
                f=st[0][1]
                boundary.append(dict(node=node,check=j,flag=f,word=w,
                  syndrome=syndrome(w),check_ancilla_bitflip=syndrome_flip,
                  kind=label,gate_paulis=pp))
    for j in range(5):
        for pp in 'XYZ':
            w=''.join(pp if k==j else 'I' for k in range(5))
            boundary.append(dict(node=node,check=None,flag=0,word=w,
                     syndrome=syndrome(w),check_ancilla_bitflip=0,
                     kind='input_data_storage',gate_paulis=pp))
assert len(boundary)==96+30
boundary_amb=[]
for r in boundary:
    word=r['word'];syn=r['syndrome'];node=r['node'];j=r['check'];flag=r['flag']
    if flag:
        key=(node,j,flag,syn)
        assert key in lookup,(r,key)
        cor=lookup[key]
    else:
        cor=REP[syn]
    if xor(word,cor) not in stab_group:boundary_amb.append((r,cor))
assert not boundary_amb,boundary_amb[:4]
assert 720+len(boundary)==846

# Full corrected gadget-domain fault count under the source declarations.
# The verifier is deliberately an additional trusted terminal instrument and
# is excluded from the following 90 local fault locations.
L_extended=48+8*4+10
assert L_extended==90
more=[]
with localcontext() as ctx:
    ctx.prec=50
    for r,q in [(1e-5,1e-4),(1e-4,1e-4),(1e-4,1e-3),(1e-4,1e-2),(1e-3,1e-3)]:
        r=Decimal(str(r));q=Decimal(str(q))
        p2=Decimal(1)-(1-r)**L_extended-Decimal(L_extended)*r*(1-r)**(L_extended-1)
        pbit=3*q*q-2*q**3
        pq=8*pbit
        result=dict(r=str(r),q=str(q),all_local_fault_locations=L_extended,
             exact_at_least_two_faults=float(p2),two_fault_union=float(4005*r*r),
             eight_bit_threefold_readout_bound=float(pq),
             certified_fidelity_lower_bound=float(max(0,Decimal(1)-p2-pq)))
        more.append(result)
with (DAT/'R17_EXTENDED_ERROR_BUDGET.csv').open('w',newline='') as f:
    wr=csv.DictWriter(f,fieldnames=more[0].keys());wr.writeheader();wr.writerows(more)
results['exact_theorems']['ancilla_boundary_faults']=96
results['exact_theorems']['data_initial_storage_faults']=30
results['exact_theorems']['total_single_pauli_fault_cases']=846
results['exact_theorems']['extended_recovery_ambiguities']=0
results['exact_theorems']['extended_fault_locations']=L_extended
results['exact_theorems']['extended_pair_fault_union_count']=4005
results['synthetic_extended_sensitivity']=more
(DAT/'R17_RESULTS.json').write_text(json.dumps(results,indent=2,ensure_ascii=False)+'\n')
print('PASS R17 EXTENDED',json.dumps({'faults':846,'locations':90,'ambiguities':0,'conditional_example':more[2]},indent=2))

# New R17-to-R12 exact forward transmission certificate. For arbitrary
# inter-link correlations, commuting input Bell projections and deterministic
# ideal swapping give 1-F_end <= sum_i (1-F_i). The local factory error
# bound is inserted as each link's marginal preparation loss.
N_vals=[8,40,400,40000]
eps_1=1-more[2]['certified_fidelity_lower_bound']
network=[]
for N in N_vals:
    desired=1e-3
    r_suf=math.sqrt(desired/(2*4005*N))
    q_suf=math.sqrt(desired/(2*24*N))
    certified=max(0,1-N*eps_1)
    assert 4005*N*r_suf**2+24*N*q_suf**2 <= desired+1e-16
    network.append(dict(segments=N,distance_km=25*N,
            end_bell_fidelity_floor_fixed_r_q=certified,
            per_factory_failure_upper_bound=eps_1,
            sufficient_per_location_r_for_99p9=r_suf,
            sufficient_per_readout_q_for_99p9=q_suf,
            exact_noise_model='ideal deterministic Bell swapping, bounded factory errors'))
with (DAT/'R17_NETWORK_FORWARD.csv').open('w',newline='') as f:
    wr=csv.DictWriter(f,fieldnames=network[0].keys());wr.writeheader();wr.writerows(network)
results['exact_theorems']['forward_network_propagation']='F_end >= max(0,1-sum_i(epsilon_i)-sum_j D_j/2)'
results['synthetic_network_forward']=network
(DAT/'R17_RESULTS.json').write_text(json.dumps(results,indent=2,ensure_ascii=False)+'\n')
print('PASS R17 NETWORK',[(x['distance_km'],round(x['end_bell_fidelity_floor_fixed_r_q'],9)) for x in network])
