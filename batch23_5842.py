# Certifies (exact set arithmetic) the partition of Appendix G.47 (p.15405):
# translates of B1..B5 in T=Z4xZ4xZ3 partition the 984 nonedges of C4xC4xC3, cost 1152.
from itertools import product, combinations
T=list(product(range(4),range(4),range(3)))
add=lambda a,b:((a[0]+b[0])%4,(a[1]+b[1])%4,(a[2]+b[2])%3)
sub=lambda a,b:((a[0]-b[0])%4,(a[1]-b[1])%4,(a[2]-b[2])%3)
U={(1,0,0),(3,0,0),(0,1,0),(0,3,0),(0,0,1),(0,0,2)}
P=lambda s:tuple(int(c) for c in s)
B=[[P(x) for x in "000 011 210 222 302 321".split()],[P(x) for x in "000 121 312".split()],
   [P(x) for x in "000 020".split()],[P(x) for x in "000 200".split()],[P(x) for x in "000 110 220 330".split()]]
blocks=set()
for b in B:
    for t in T: blocks.add(frozenset(add(x,t) for x in b))
non={frozenset((u,w)) for u,w in combinations(T,2) if sub(w,u) not in U}
assert len(non)==984
cov={}
for K in blocks:
    for u,w in combinations(sorted(K),2):
        e=frozenset((u,w)); assert e in non, "block contains an active pair"
        cov[e]=cov.get(e,0)+1
assert set(cov)==non and all(v==1 for v in cov.values())
cost=2*sum(len(K) for K in blocks)
print("blocks",len(blocks),"cost",cost)
assert cost==1152
