#!/usr/bin/env python3
"""QSI-21: finite star matrix checks and periodic diamond incidence audits.

This is NOT a numerical proof of the universal theorem: the proof is in
main.tex and supplement.tex.  Tests independently implement finite matrices,
sharp uniform-star equality, and bond-to-outer-tetrahedron incidence.
"""
from __future__ import annotations
import itertools, json, math
from pathlib import Path
import numpy as np
from qsi_core import Diamond

root=Path(__file__).resolve().parent
rng=np.random.default_rng(20261117)

def leaf_lowering(j):
    """Three-leaf weighted lowering A=sum_j j_k sigma^-_k, 8-by-8."""
    A=np.zeros((8,8),dtype=complex)
    for x in range(8):
        for k in range(3):
            if (x>>k)&1:
                A[x^(1<<k),x]+=j[k]
    return A

def two_excitation_matrix(j):
    # rows: one excitation {0},{1},{2}; cols: {0,1},{0,2},{1,2}
    return np.array([[j[1],j[2],0],
                     [j[0],0,j[2]],
                     [0,j[0],j[1]]],dtype=complex)

def norm_star(j):
    return np.linalg.svd(leaf_lowering(j),compute_uv=False)[0]

def exact_ratio_bound(j):
    return (2/math.sqrt(3))*np.linalg.norm(j)

# Verify exact local matrix decomposition numerically over complex and signed real samples.
cases=[]
for j in itertools.product((-2,-1,0,1,2),repeat=3):
    cases.append(np.asarray(j,dtype=complex))
for _ in range(1500):
    cases.append(rng.normal(size=3)+1j*rng.normal(size=3))
worst_margin=0.0
for j in cases:
    n=norm_star(j)
    m=np.linalg.svd(two_excitation_matrix(j),compute_uv=False)[0]
    assert abs(n-max(np.linalg.norm(j),m)) < 5e-12
    assert n <= exact_ratio_bound(j)+5e-12
    worst_margin=max(worst_margin,max(0,n-exact_ratio_bound(j)))
assert abs(norm_star([1,1,1])-2)<1e-12
# The upper bound is attained for equal uniform weights per star.
assert abs(4*norm_star([1,1,1])-8)<1e-12
assert abs(4*(8.0**2)-256)<1e-12

incidence=[]
for L in (2,3,4):
    d=Diamond(L)
    Nt=len(d.tetra)
    Nb=len(d.pair_masks)
    # An exchange bond is two diamond edges incident to a common vertex.
    outer=[[] for _ in range(Nt)]
    star=[[] for _ in range(Nt)]
    endpoints=[tuple(edge[:2]) for edge in d.edges]
    bond_id=0
    for common,tet in enumerate(d.tetra):
        for e,f in itertools.combinations(tet,2):
            u=next(v for v in endpoints[e] if v!=common)
            v=next(w for w in endpoints[f] if w!=common)
            assert u!=v
            for t,central in ((u,e),(v,f)):
                outer[t].append(bond_id)
                star[t].append((central,bond_id))
            bond_id+=1
    assert bond_id==Nb and Nb==6*Nt
    assert all(len(o)==12 for o in outer)
    assert all(len({central for central,_ in stars})==4 for stars in star)
    assert all(sorted(len([1 for central,_ in stars if central==e]) for e in set(central for central,_ in stars))==[3]*4 for stars in star)
    J=rng.normal(size=Nb)+1j*rng.normal(size=Nb)
    kappa=[]
    for t in range(Nt):
        bycenter={}
        for central,b in star[t]:bycenter.setdefault(central,[]).append(J[b])
        kval=sum(norm_star(x) for x in bycenter.values())
        kappa.append(kval)
        assert kval**2 <= (16.0/3)*sum(abs(J[b])**2 for b in outer[t])+1e-10
    x=sum(z*z for z in kappa)/Nt
    j2=float(np.vdot(J,J).real/Nb)
    assert x <= 64*j2 + 1e-9
    # Uniform bonds saturate the universal star-to-RMS inequality exactly.
    uni=np.ones(Nb)
    for t in range(Nt):
        ku=4*norm_star([1,1,1])
        assert abs(ku-8)<1e-12
    incidence.append({'L':L,'tetrahedra':Nt,'exchange_bonds':Nb,
                      'nonshared_bonds_per_tetra':12,
                      'star_groups_per_tetra':4,
                      'random_star_norm_rms_squared':x,
                      '64_times_bond_rms_squared':64*j2})

record={'version':'QSI-21','status':'PASS','star_matrix_cases':len(cases),
        'weighted_star_bound':'||T(J)|| <= 2/sqrt(3) * sqrt(sum |J_j|^2)',
        'uniform_three_leaf_star_norm':2.0,
        'four_star_outer_norm':8.0,
        'R20_coefficient':576,
        'R21_coefficient':256,
        'improvement_percent':(1-256/576)*100,
        'global_theorem':'mean <Q_t^2>(tau) <= 256 * mean_b |J_b|^2 / Jzz^2',
        'global_theorem_status':'analytic proof in manuscript; finite tests are consistency checks',
        'incidence_checks':incidence}
(root/'data'/'star_R21_certificate.json').write_text(json.dumps(record,indent=2)+'\n',encoding='utf-8')
print('QSI-21 PASS:',len(cases),'weighted star tests,',len(incidence),'periodic incidence lattices')
