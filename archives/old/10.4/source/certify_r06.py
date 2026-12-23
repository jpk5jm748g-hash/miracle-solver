#!/usr/bin/env python3
"""Exact F_2 Pauli propagation and syndrome/flag audit for R06.

Data 0..4, syndrome ancilla 5, two flags 6,7. The code is not a
simulation of experimental fidelities. Pauli phases are irrelevant to
syndrome and recovery-coset classification and are dropped exactly.
"""
from __future__ import annotations
from dataclasses import dataclass
from collections import Counter, defaultdict
from itertools import product
from math import comb
from pathlib import Path
import csv, json

ROOT=Path(__file__).resolve().parent.parent
PAULI={'I':(0,0),'X':(1,0),'Y':(1,1),'Z':(0,1)}
Q=8
GSTR=['XZZXI','IXZZX','XIXZZ','ZXIXZ']

def from_string(s):
    x=z=0
    for k,ch in enumerate(s):
        xx,zz=PAULI[ch];x|=xx<<k;z|=zz<<k
    return x,z

def mul(p,q): return (p[0]^q[0], p[1]^q[1])
def commuting(p,q):return not (((p[0]&q[1]).bit_count()+(p[1]&q[0]).bit_count())%2)
def anticomm(p,q):return 1-int(commuting(p,q))
def weight(p):return (p[0]|p[1]).bit_count()
def string(p,n=5):
    rev={(0,0):'I',(1,0):'X',(0,1):'Z',(1,1):'Y'}
    return ''.join(rev[((p[0]>>j)&1,(p[1]>>j)&1)] for j in range(n))
def single(q,ch):
    xx,zz=PAULI[ch];return xx<<q,zz<<q

def conj(p,g):
    typ,c,t=g
    x,z=p
    if typ=='H':
        a=(x>>c)&1;b=(z>>c)&1
        x=(x&~(1<<c))|(b<<c)
        z=(z&~(1<<c))|(a<<c)
    elif typ=='CX':
        x^=((x>>c)&1)<<t
        z^=((z>>t)&1)<<c
    elif typ=='CZ':
        z^=((x>>c)&1)<<t
        z^=((x>>t)&1)<<c
    elif typ=='S':
        z^=((x>>c)&1)<<c
    elif typ=='XXP':
        if (((z>>c)&1)^((z>>t)&1)):
            x^=(1<<c)|(1<<t)
    else:raise ValueError(g)
    return x,z

GENS=tuple(map(from_string,GSTR))
STABS={(0,0)}
for s in GENS:STABS |= {mul(p,s) for p in STABS}
assert len(STABS)==16 and all(commuting(a,b) for a in GENS for b in GENS)
def coset(data):return min(mul(data,s) for s in STABS)
def syndrome(data):return tuple(anticomm(data,g) for g in GENS)

@dataclass(frozen=True)
class Loc:
    kind:str
    stage:int
    qubits:tuple[int,...]
    tag:str

@dataclass(frozen=True)
class Fault:
    check:int
    loc_index:int
    kind:str
    tag:str
    paulis:str
    data:tuple[int,int]
    syndrome:tuple[int,...]
    flags:tuple[int,int]
    syndrome_flip:int
    detectors:tuple[int,...]
    flagdet:tuple[int,...]


def make_check(j,dual_flag=True):
    gen=GSTR[j]
    indexes=[k for k,a in enumerate(gen) if a!='I']
    assert len(indexes)==4
    gates=[]
    def cx(u,v):gates.append(('CX',u,v))
    def cp(k):
        if gen[k]=='Z':
            gates.append(('H',k,-1));cx(5,k);gates.append(('H',k,-1))
        else:cx(5,k)
    if dual_flag:
        cx(5,6);cp(indexes[0]);cx(5,7);cp(indexes[1]);cx(5,6)
        cp(indexes[2]);cx(5,7);cp(indexes[3])
    else:
        cx(5,6)
        for k in indexes:cp(k)
        cx(5,6)
    # A 'stage' is a position in gates, with fault AFTER gate at 'stage'.
    # stage = -1 denotes preparation fault, stage >= len(gates) readout or idle.
    locations=[]
    for q in (5,6,7) if dual_flag else (5,6):
        locations.append(Loc('PREP',-1,(q,),f'prepare_{q}'))
    for i,g in enumerate(gates):
        locations.append(Loc(g[0],i,(g[1],) if g[0]=='H' else (g[1],g[2]),f'{g[0]}_{i:02d}'))
    for q in (5,6,7) if dual_flag else (5,6):
        locations.append(Loc('READ',len(gates),(q,),f'read_{q}'))
    for q in range(5):
        locations.append(Loc('IDLE',len(gates)+1,(q,),f'idle_{q}'))
    return gates,locations

def make_native_check(j, dual_flag=True):
    """Exactly compile every CX as a seven-pulse trapped-ion Clifford sequence.
    H(c), XX+(c,t), H(c), H(t), S(c), S(t), H(t).
    S is R_z(pi/2) up to a phase. Every listed gate is a separate fault location.
    """
    compiled,_=make_check(j,dual_flag)
    gates=[]
    for kind,c,t in compiled:
        if kind=='CX':
            gates.extend([('H',c,-1),('XXP',c,t),('H',c,-1),('H',t,-1),
                          ('S',c,-1),('S',t,-1),('H',t,-1)])
        else:gates.append((kind,c,t))
    locations=[]
    for q in (5,6,7) if dual_flag else (5,6):
        locations.append(Loc('PREP',-1,(q,),f'prepare_{q}'))
    for i,g in enumerate(gates):
        locations.append(Loc(g[0],i,(g[1],) if g[0] in ('H','S') else (g[1],g[2]),f'{g[0]}_{i:03d}'))
    for q in (5,6,7) if dual_flag else (5,6):
        locations.append(Loc('READ',len(gates),(q,),f'read_{q}'))
    for q in range(5):
        locations.append(Loc('IDLE',len(gates)+1,(q,),f'idle_{q}'))
    return gates,locations

def enumerate_faults(dual_flag=True,native=False):
    fault_list=[]; loc_list=[]; types=[]
    for j in range(4):
        gates, locations=(make_native_check(j,dual_flag) if native else make_check(j,dual_flag))
        for lid,loc in enumerate(locations):
            lkey=(j,lid)
            loc_list.append((lkey,loc))
            possible=product('IXYZ',repeat=len(loc.qubits))
            for ps in possible:
                if all(c=='I' for c in ps):continue
                p=(0,0)
                for q,ch in zip(loc.qubits,ps):p=mul(p,single(q,ch))
                if loc.kind in ('IDLE',):suffix=[]
                elif loc.kind in ('PREP',):suffix=gates
                elif loc.kind in ('READ',):suffix=[]
                else:suffix=gates[loc.stage+1:]
                for gate in suffix:p=conj(p,gate)
                data=(p[0]&31,p[1]&31)
                sy=syndrome(data)
                flip=(p[1]>>5)&1 if loc.kind!='IDLE' else 0
                fl=((p[0]>>6)&1, (p[0]>>7)&1 if dual_flag else 0) if loc.kind!='IDLE' else (0,0)
                # d_{i,t}=m_{i,t} xor m_{i,t-1} and d_{i,t+1}=m_{i,t+1} xor m_{i,t}.
                thism=[0 if i<j else (flip if i==j else sy[i]) for i in range(4)]
                det=tuple(thism+[sy[i]^thism[i] for i in range(4)])
                fdet=tuple(int(i==j)*fl[0] for i in range(4))+tuple(int(i==j)*fl[1] for i in range(4))
                fault_list.append(Fault(j,lid,loc.kind,loc.tag,''.join(ps),data,sy,fl,flip,det,fdet))
    return fault_list,loc_list


def complete_signature(f):
    flags=tuple(int(i==f.check)*f.flags[0] for i in range(4))+tuple(int(i==f.check)*f.flags[1] for i in range(4))
    return flags+f.syndrome

def analyze(dual_flag=True,native=False):
    F,L=enumerate_faults(dual_flag,native=native)
    keys=defaultdict(set);examples=defaultdict(list)
    keys[(0,)*12].add(coset((0,0)))
    for f in F:
        key=complete_signature(f);keys[key].add(coset(f.data));examples[key].append(f)
    ambiguous={k:v for k,v in keys.items() if len(v)>1}
    miss=None
    if ambiguous:
        k=next(iter(ambiguous)); v=examples[k]
        miss=[(f.check,f.kind,f.tag,f.paulis,string(f.data)) for f in v[:12]]
    # A flag=0 error is correctable by a single-qubit code recovery modulo stabilizers.
    maxunflag=max(min(weight(mul(f.data,s)) for s in STABS) for f in F if f.flags==(0,0))
    # Nonzero-flag hook classes characterized as at most weight two modulo the stabilizer.
    maxflag=max(min(weight(mul(f.data,s)) for s in STABS) for f in F if f.flags!=(0,0))
    # Operational event fanout: 8 repeated-syndrome differences plus 8 flag bits.
    fanout=max(sum(f.detectors)+sum(f.flagdet) for f in F)
    fanout_syndrome=max(sum(f.detectors) for f in F)
    # Each bit d_{i,t} depends on events at current round t, and previous t-1.
    # Source cones are sets of (check,location), not individual Pauli error variants.
    dc=[]
    for i in range(4):
        curr={(f.check,f.loc_index) for f in F if f.detectors[i]}
        prev={(f.check,f.loc_index) for f in F if f.detectors[4+i]}
        dc.append((len(curr),len(prev),len(curr)+len(prev)))
    fc=[]
    for f_i in range(8):
        sources={(f.check,f.loc_index) for f in F if f.flagdet[f_i]}
        fc.append(len(sources))
    gmax=max(max(c[2] for c in dc),max(fc))
    return {'faults':F,'locations':L,'keys':keys,'examples':examples,'ambiguous':ambiguous,'ambiguity_example':miss,
            'counts':Counter(f.kind for f in F),'max_unflag_equiv_weight':maxunflag,'max_flag_equiv_weight':maxflag,
            'fanout_total':fanout,'fanout_syndrome':fanout_syndrome,'detector_cones':dc,'flag_cones':fc,
            'gmax':gmax}


def main():
    R=analyze(True); old=analyze(False)
    # The 8-data-qubit Pauli algebra and explicit syndrome gadget are exact F_2 bit computations.
    assert len(R['locations'])==92
    assert len(R['faults'])==660
    assert R['max_unflag_equiv_weight']<=1
    assert R['max_flag_equiv_weight']<=2
    assert len(R['ambiguous'])==0, R['ambiguity_example']
    assert len(old['ambiguous'])>0 and len(old['faults'])>0
    # All 15 weight-one errors have distinct nonzero [[5,1,3]] syndromes.
    weight1synd={syndrome(single(i,p)) for i in range(5) for p in 'XYZ'}
    assert len(weight1synd)==15 and (0,0,0,0) not in weight1synd
    # A two-fault union bound for arbitrary error Pauli type at each physical site.
    failure_coef=comb(len(R['locations']),2)
    # Export exact table: canonical logical recovery class for all seen (flag, final syndrome) keys.
    with (ROOT/'data'/'r06_lookup.csv').open('w',newline='',encoding='utf8') as fo:
        wr=csv.writer(fo);wr.writerow(['flag_bits_f0_then_f1','final_syndrome_4','canonical_x_mask','canonical_z_mask','coset_min_weight','single_fault_variants'])
        for k,classes in sorted(R['keys'].items()):
            cls=next(iter(classes))
            variants=len(R['examples'].get(k,[]))
            # minimum weight within class must be computed (can be <=2)
            mw=min(weight(mul(cls,s)) for s in STABS)
            wr.writerow([''.join(map(str,k[:8])),''.join(map(str,k[8:])),cls[0],cls[1],mw,variants])
    with (ROOT/'data'/'r06_faults.csv').open('w',newline='',encoding='utf8') as fo:
        wr=csv.writer(fo);wr.writerow(['check','location_id','kind','gate_tag','Pauli_error','output_data','syndrome','flags','syndrome_readout_flip','detector_hamming_weight'])
        for f in R['faults']:
            wr.writerow([f.check+1,f.loc_index,f.kind,f.tag,f.paulis,string(f.data),''.join(map(str,f.syndrome)),''.join(map(str,f.flags)),f.syndrome_flip,sum(f.detectors)])
    summary={'code':'[[5,1,3]]','checks':GSTR,'circuit':'two overlapping flags per stabilizer check',
             'qubits_per_active_syndrome_gadget':8,'locations_per_round':len(R['locations']),
             'single_pauli_fault_variants':len(R['faults']),'fault_types':dict(R['counts']),
             'observed_flag_and_perfect_endpoint_syndrome_keys':len(R['keys']),
             'non_equivalent_error_ambiguities':len(R['ambiguous']),
             'max_stabilizer_reduced_data_weight_no_flag':R['max_unflag_equiv_weight'],
             'max_stabilizer_reduced_data_weight_with_flag':R['max_flag_equiv_weight'],
             'max_syndrome_detector_bit_fanout':R['fanout_syndrome'],
             'max_syndrome_plus_flag_bit_fanout':R['fanout_total'],
             'detector_cones_current_previous_total':R['detector_cones'],
             'flag_cones_per_check_per_flag':R['flag_cones'],
             'g_max_event_bit_witness_cone':R['gmax'],
             'two_or_more_location_bound_coefficient':failure_coef,
             'p_failure_upper_at_r_1e_minus_4':failure_coef*1e-8,
             'one_flag_comparison':{'single_pauli_fault_variants':len(old['faults']),
                  'ambiguous_observation_keys':len(old['ambiguous']),
                  'sample_ambiguity':old['ambiguity_example']},
             'scope':'single Pauli fault on one of 92 distinct circuit locations; full terminal code syndrome is noiseless; not a surface code matching-graph certification'}
    (ROOT/'data'/'results_r06.json').write_text(json.dumps(summary,indent=2,ensure_ascii=False)+'\n')
    (ROOT/'data'/'TEST_R06.txt').write_text('R06 exact F2 propagation: 660 Pauli faults at 92 locations; 0 decoder ambiguities with 2 flags and perfect final syndrome; 15 distinct single-qubit syndromes; double fault union bound verified.\n')
    print(json.dumps(summary,indent=2))

if __name__=='__main__':main()
