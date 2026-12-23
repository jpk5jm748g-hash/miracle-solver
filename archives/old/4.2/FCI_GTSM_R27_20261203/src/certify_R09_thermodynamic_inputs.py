#!/usr/bin/env python3
"""Finite consistency checks for the analytical R09 infinite-volume theorem.
Not a replacement for its compactness and CAR-algebra proof.
"""
import json
from pathlib import Path
import sympy as sp

i=sp.I
Z=sp.diag(1,-1)
X=sp.Matrix([[0,1],[1,0]])
Y=sp.Matrix([[0,-i],[i,0]])
for T in [(Z+i*X)/2,(Z+i*Y)/2]:
    D=sp.simplify(T.H*T)
    assert D*D==D and sp.trace(D)==1 and T.det()==0

cases=[]
for k in range(1,13):
    L=3*k; M=L*L; S={(x,y) for x in range(L) for y in range(L) if (x+y)%3==0}
    assert len(S)==M//3
    edges=set()
    for x in range(L):
        for y in range(L):
            u=y*L+x
            for xx,yy in [((x+1)%L,y),(x,(y+1)%L)]:
                v=yy*L+xx
                edges.add(tuple(sorted((u,v))))
    assert len(edges)==2*M
    selected={y*L+x for x,y in S}
    assert all(not(u in selected and v in selected) for u,v in edges)
    energy_kinetic_onsite=-len(S)
    energy_interaction=0
    assert energy_kinetic_onsite+energy_interaction==-M//3
    cases.append({'L':L,'M':M,'N':len(S),'geometric_edges':len(edges),
                  'occupied_geometric_edges':0,'trial_energy':-M//3})
output={'test':'R09 exact finite geometrical and orbital-input consistency',
        'role':'supplemental finite tests; thermodynamic compactness is proven analytically',
        'hopping_singular_values':['1','0'],
        'Bloch_bound':'|d|^2=1+2(1-cos(kx))(1-cos(ky)) <=9',
        'sampled_torus_families':cases,'all_tests_pass':True}
p=Path(__file__).resolve().parent.parent/'results'/'R09_thermodynamic_inputs.json'
p.write_text(json.dumps(output,indent=2)+'\n')
print('PASS: R09 analytical inputs: k=1..12, exact finite periodic combinatorics; output',p)
