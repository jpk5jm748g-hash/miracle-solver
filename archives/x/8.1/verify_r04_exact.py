"""Exact rational finite-grid regression; the proofs, not grid testing, establish the theorems."""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import comb
import json
D=12
spectra=[tuple(reversed(x)) for x in combinations_with_replacement(range(D+1),3) if sum(x)==D]
all_vectors=list(combinations_with_replacement(range(D+1),3))
comparisons=0
for lam in spectra:
    for p in range(1,D+1):
        b=[]; left=p
        for x in lam:
            b.append(min(x,left));left-=b[-1]
        assert sum(b)==p
        for v in all_vectors:
            mu=v[::-1]
            if sum(mu)==p and all(x<=y for x,y in zip(mu,lam)):
                assert sum(x*x for x in mu)<=sum(x*x for x in b)
                for w in spectra:
                    assert sum(x*y for x,y in zip(mu,w))<=sum(x*y for x,y in zip(b,w))
                comparisons+=1
# Exact extremal count laws; both endpoints attained on the count support.
def bounds(M,N,mu):
    return max(F(0),(mu-N+1)/(M-N+1)),min(F(1),mu/N)
for M in range(1,13):
    for N in range(1,M+1):
        for z in range(2*M+1):
            mu=F(z,2); lo,hi=bounds(M,N,mu)
            ys=[]
            for i in range(M+1):
                for j in range(i,M+1):
                    if i==j:
                        if mu==i:ys.append(F(int(i>=N)))
                    elif i<=mu<=j:
                        a=(mu-i)/(j-i)
                        ys.append((1-a)*int(i>=N)+a*int(j>=N))
            assert min(ys)==lo and max(ys)==hi
result={'arithmetic':'Python standard library Fraction and integers, local exact regression (not external solver)', 'denominator':D,'spectra':len(spectra),'admissible_filter_vectors':comparisons,'yield_example_global_lower':str(bounds(10700,10000,F(99,100)*10700)[0]),'yield_example_tile_lower':str(bounds(107,100,F(99,100)*107)[0])}
print(json.dumps(result,indent=2))
with open('r04_exact_checks.json','w') as f: json.dump(result,f,indent=2)
