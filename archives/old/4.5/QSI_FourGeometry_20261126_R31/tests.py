#!/usr/bin/env python3
"""Reproduction checks for exact graph, rational moments, two-spin spin algebra."""
import json, pathlib, collections
import numpy as np
from qsi_core import Diamond
from exact_integer_moments import one_momentum
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
root=pathlib.Path(__file__).resolve().parent
D=Diamond(2)
assert len(D.edges)==32 and len(D.tetra)==16 and len(D.pair_masks)==96
assert len(D.cycles(4))==24 and len(D.cycles(6))==128
assert len(D.contractible_hexagons())==32
states=D.ice_enumerate()
assert len(states)==2970
assert all(D.is_ice(s) and D.charge_energy_units(s)==0 for s in states)
assert all(D.charge_energy_units(s ^ (1<<k))==1 for s in states[:10] for k in range(32))
nb=D.ring_graph(states)
rows=[i for i,ns in enumerate(nb) for j in ns]
cols=[j for i,ns in enumerate(nb) for j in ns]
G=csr_matrix((np.ones(len(rows),dtype=np.int8),(rows,cols)),shape=(len(states),)*2)
assert (G-G.T).nnz==0 and G.nnz==15360
num,labels=connected_components(G,directed=False)
sizes=collections.Counter(labels);counts=collections.Counter(sizes.values())
assert num==493 and counts=={384:1,140:12,72:6,1:474},counts
largest=max(sizes,key=sizes.get)
ids=[i for i,j in enumerate(labels) if j==largest]
lookup={j:i for i,j in enumerate(ids)}
ns2=[[lookup[j] for j in nb[k]] for k in ids]
assert all(len(k)==8 for k in ns2)
assert all(D.flux(states[i])==D.flux(states[j]) for i,n in enumerate(nb) for j in n)
assert sum(D.flux(s)==(0,0,0) for s in states)==396
for h,result in [((1,0,0),('5/12','1','3')),((1,1,0),('1/3','4/3','16/3')),((2,1,0),('35/132','7/11','21/11')),((2,0,0),('0','0','0'))]:
 a=one_momentum(D,states,ids,ns2,h)
 assert (a['m0_exact'],a['m1_over_g_exact'],a['m2_over_g2_exact'])==result
 assert a['elastic_exact']=='0'
# Exactly 4x4 local commutator operator on one exchange bond.
Splus=np.array([[0.,1.],[0.,0.]])
Sminus=Splus.T
S_z=np.diag([.5,-.5])
T=np.kron(Splus,Sminus)
assert np.linalg.norm(1j*(T-T.T),2)==1
q=np.kron(S_z,np.eye(2))
assert np.allclose(q@T-T@q,T)
# Reproduce upper estimate at v/Delta=1/4; analytic monotonic proof is in Supplement.
t=.25
R=1/(1-2*t)+(1+t/(1-2*t))**2/(1-t-t*t/(1-2*t))
assert abs(R-5.6)<1e-12 and R<6
mfile=root/'data'/'microscopic_L4_path_audit.json'
if mfile.exists():
 m=json.loads(mfile.read_text())
 assert m['third_order_scalar_paths']==1024 and all(k==12 for k in m['third_order_hex_paths_each'])
print('PASS: all exact graph, flux, Gaussian-integer, local-spin and perturbative-coefficient tests.')
