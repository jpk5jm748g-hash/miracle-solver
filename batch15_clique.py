#!/usr/bin/env python3
"""Batch 15, Sec. 9.4 p. 8888: an explicit clique partition of the 984 nonedges that
beats the 100-seed greedy partition (1436 added capacitors) and a lower bound.
Exact integer/set arithmetic only; runs in well under a second.
Optional argument: path to r05_exact.json, to check that the active graph equals the
torus C4 x C4 x C3 under the same vertex ordering as r10_star.py."""
import itertools, json, sys
T=[(a,b,c) for a in range(4) for b in range(4) for c in range(3)]   # same order as r10_star.py
idx={v:i for i,v in enumerate(T)}
add=lambda x,y:((x[0]+y[0])%4,(x[1]+y[1])%4,(x[2]+y[2])%3)
UNITS=[(1,0,0),(3,0,0),(0,1,0),(0,3,0),(0,0,1),(0,0,2)]
E={frozenset((idx[x],idx[add(x,u)])) for x in T for u in UNITS}
assert len(E)==144
if len(sys.argv)>1:
    S=json.load(open(sys.argv[1]))['schedule']['slots']
    E2={frozenset((idx[tuple(a)],idx[tuple(b)])) for s in S for a,b in s}
    assert E2==E, 'active graph differs from torus'
    print('active graph of r05_exact.json = torus C4xC4xC3: OK')
NON={frozenset(p) for p in itertools.combinations(range(48),2)}-E
assert len(NON)==984
# base blocks (translation orbits under Z4xZ4xZ3)
BASE=[((0,0,0),(0,1,1),(2,1,0),(2,2,2),(3,0,2),(3,2,1)),
      ((0,0,0),(1,2,1),(3,1,2)),
      ((0,0,0),(0,2,0)),
      ((0,0,0),(2,0,0)),
      ((0,0,0),(1,1,0),(2,2,0),(3,3,0))]
blocks=set()
for B in BASE:
    for t in T: blocks.add(frozenset(idx[add(x,t)] for x in B))
blocks=list(blocks)
cover=[frozenset(p) for K in blocks for p in itertools.combinations(sorted(K),2)]
assert len(cover)==len(set(cover))==984, 'not exactly once'
assert set(cover)==NON, 'not the nonedge set'
for K in blocks:                                   # each block is a clique of nonedges
    assert all(frozenset(p) in NON for p in itertools.combinations(K,2))
from collections import Counter
sizes=Counter(len(K) for K in blocks)
cost=sum(4 if len(K)==2 else 2*len(K) for K in blocks)
cv=Counter(v for K in blocks for v in K)
print('block sizes',dict(sorted(sizes.items())),'blocks',len(blocks))
print('added passive capacitors',cost,'(greedy: 1436); per-vertex clique count',set(cv.values()))
assert cost==1152 and set(cv.values())=={12}
