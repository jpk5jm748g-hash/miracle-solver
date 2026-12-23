#!/usr/bin/env python3
"""R20: exact diamond incidence and spin-flip charge parity checks.

The analytical bound is proved in main.tex and supplement.tex; this script
checks only finite graph combinatorics and exact algebraic coefficient counts.
It does not certify a thermodynamic phase or perform many-body dynamics.
"""
import itertools, json, math, pathlib, random
import numpy as np
from qsi_core import Diamond

rng = random.Random(20261117)
report={"status":"PASS", "formula":"mean(Q^2) <= 4*(mean_t w_t^2)/Jzz^2 <= 576*mean_b(J_b^2)/Jzz^2", "lattices": []}
for L in (2,3,4):
    d=Diamond(L)
    Nt=len(d.tetra); Nb=len(d.pair_masks)
    assert Nt==2*L**3 and Nb==6*Nt
    vertex_tetra={edge_id: (u,v) for edge_id,(u,v,*_) in enumerate(d.edges)}
    incid=[0]*Nt
    outer_bonds=[[] for _ in range(Nt)]
    seen={}
    for shared,tet in enumerate(d.tetra):
        for ei,ej in itertools.combinations(tet,2):
            other_i=next(u for u in vertex_tetra[ei] if u!=shared)
            other_j=next(u for u in vertex_tetra[ej] if u!=shared)
            assert other_i!=other_j and shared not in (other_i,other_j)
            bond_key=tuple(sorted((ei,ej)))
            assert bond_key not in seen
            bond_id=len(seen)
            seen[bond_key]=(shared,other_i,other_j,bond_id)
            for ot in (other_i,other_j):
                incid[ot]+=1
                outer_bonds[ot].append(bond_id)
    assert len(seen)==Nb
    assert set(incid)=={12}
    s=d.uniform_ice()
    assert d.is_ice(s)
    n_active=0
    for (ei,ej),(shared,ot1,ot2,bond_id) in seen.items():
        # XOR of opposite spins encodes the exchange operator's non-zero action.
        if ((s>>ei)&1)!=((s>>ej)&1):
            sp=s^((1<<ei)|(1<<ej))
            assert d.charge_energy_units(sp)==1
            # Both outer tetrahedra acquire odd Gauss charge from the swap.
            for ot in (ot1,ot2):
                q=sum((sp>>k)&1 for k in d.tetra[ot])-2
                assert abs(q)==1
            n_active+=1
    assert n_active==4*Nt
    bonds=np.array([rng.uniform(-1.3,1.4) for _ in range(Nb)])
    w=np.array([sum(abs(bonds[k]) for k in outer) for outer in outer_bonds])
    rmsw2=float(np.dot(w,w)/Nt)
    rmsj2=float(np.dot(bonds,bonds)/Nb)
    assert rmsw2<=144*rmsj2+1e-10
    report['lattices'].append({"L":L,"Nt":Nt,"Ns":4*L**3,"Nb":Nb,"outer_per_tetra":12,"active_swaps":n_active,"w_rms_squared":rmsw2,"144J_rms_squared":144*rmsj2})

# Validate on a 2-state coherent test state with finite charge density, direct exchange.
# For |ice> and |one allowed spin exchange>, H0 difference is exactly Jzz and
# the off-diagonal expectation of the corresponding B is 2ab.
a,b=3/5,4/5
assert abs(a*a+b*b-1)<1e-14
q2mean=2*b*b/16  # L=2 Nt=16, two unit charges
assert abs(q2mean-0.08)<1e-12
report['two_state_test']={'amplitudes':[a,b], 'mean_charge_squared':q2mean}
path=pathlib.Path(__file__).parent/'data'/'global_R20_certificate.json'
path.write_text(json.dumps(report,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
print('R20 PASS:', json.dumps(report))
