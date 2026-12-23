"""Exhaustive finite Pauli stabilizer verification of the [[5,1,3]] code."""
from itertools import combinations, product
from pathlib import Path

G=['XZZXI','IXZZX','XIXZZ','ZXIXZ']
I='IIIII'
X='X'*5
Z='Z'*5

def symplectic(p):
    return tuple(int(x in 'XY') for x in p), tuple(int(x in 'ZY') for x in p)

def commute(a,b):
    xa,za=symplectic(a);xb,zb=symplectic(b)
    return sum(x*y+z*w for x,y,z,w in zip(xa,zb,za,xb))%2==0

def mulphasefree(a,b):
    return ''.join({frozenset(('I',z)):z for z in 'XYZ'}.get(frozenset((u,v)),
       'I' if u==v else next(z for z in 'XYZ' if z not in (u,v))) for u,v in zip(a,b))

assert all(commute(a,b) for a,b in combinations(G,2))
S=set()
for bits in product([0,1],repeat=4):
    w=I
    for include,g in zip(bits,G):
        if include:w=mulphasefree(w,g)
    S.add(w)
assert len(S)==16
assert all(sum(z!='I' for z in p)==4 for p in S if p!=I)
err=[''.join('IXYZ'[i] if j==site else 'I' for j in range(5)) for site in range(5) for i in range(1,4)]
syndromes=[tuple(int(not commute(p,g)) for g in G) for p in err]
assert len(err)==15 and len(set(syndromes))==15
assert all(any(bits) for bits in syndromes)
logical='IIXYX'
assert all(commute(logical,g) for g in G)
assert logical not in S and sum(x!='I' for x in logical)==3
assert not commute(logical,Z)

out=f"PASS 5-qubit stabilizer test: 4 mutually commuting independent generators; 15 nonidentity stabilizers have weight 4; 15 distinct nonzero syndromes for single-qubit X,Y,Z; weight-three nontrivial logical Pauli {logical}.\n"
(Path(__file__).resolve().parent.parent/'data'/'TEST_FIVE_CODE_R04.txt').write_text(out)
print(out)
